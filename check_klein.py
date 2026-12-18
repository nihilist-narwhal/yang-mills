"""Continuous-spin sanity checks for E47. Build check_klein.cpp first."""
from concurrent.futures import ThreadPoolExecutor
import math
import subprocess
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss


def square2(beta, n=96):
    # Integrate the two black spins analytically, then both white spins.
    x, w = leggauss(n)
    w = w/2
    s = 1-x*x
    def F(v):
        a = (2*beta)*np.sqrt(v)
        return np.sinh(a)/a
    single = F(1+x[:, None]**2+2*np.outer(x, x))
    denominator = w @ (single*single.T) @ w
    # Fix the y components on white, average over their independent azimuths.
    c2 = np.cos((np.arange(n)+.5)*np.pi/n)**2
    double = F(s[:, None, None]*c2+x[None, :, None]**2).mean(axis=2)
    numerator = w @ (double*double.T) @ w
    return numerator/denominator


def task(run):
    beta, mode, j, nodes, sweeps = run
    t, w = leggauss(nodes)
    seed = 293077 + int(100*beta)*1234 + mode*937 + j*17 + nodes*131101
    data = f"{beta} {mode} {nodes} {sweeps} {seed}\n"+''.join(
        f"{(z+1)/2} {p/2}\n" for z,p in zip(t,w))
    return float(subprocess.check_output([sys.argv[1]],input=data,text=True))


def report(beta, nodes, sweeps, repeats, pool):
    jobs = [(beta, mode, j, nodes, sweeps) for j in range(repeats) for mode in range(4)]
    logs = np.array(list(pool.map(task, jobs))).reshape(repeats,4)
    r = square2(beta)
    np.testing.assert_allclose(r, square2(beta,64), rtol=1e-10)
    _, u, big, purity = np.exp(logs.T)
    # Odd-sector purity and the threshold for a ratio increase.
    threshold = 2*purity*(1-r)/(1-u)**2
    odd = 2*purity*(1-big)/(1-u)**2
    data = np.column_stack([logs,threshold,odd,logs[:,2]-math.log(r)])
    print(beta, nodes, f"r2={r:.7g}", " ".join(
        f"{x:.5g}({e:.2g})" for x,e in zip(data.mean(axis=0),
        data.std(axis=0,ddof=1)/math.sqrt(repeats))),flush=True)


if __name__ == '__main__':
    print("beta nodes r2  log_r2  log_u  log_r4  log_P  threshold  odd_purity  log(r4/r2)")
    nodes, sweeps, repeats = map(int,sys.argv[2:5])
    with ThreadPoolExecutor(4) as pool:
        for beta in map(float,sys.argv[5:]):
            report(beta,nodes,sweeps,repeats,pool)
