"""E41. Rotor winding and time-symmetric pair tests. Floating point only."""
from math import asinh, cos, exp, log, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import ive


def winding(beta):
    # The odd primitive vanishes at zero. Avoid subtracting nearly equal
    # second and first moments of its derivative at large beta.
    i0 = exp(beta)*ive(0, beta)
    def g(x):
        return x - quad(lambda z: exp(-beta*cos(z))/i0, 0, x)[0]
    den = quad(lambda x: exp(beta*cos(x))*g(x)**2/(pi*i0), 0, pi,
               epsabs=1e-12)[0]
    return 2*(1-i0**-2)*i0**-2/den


def trial(beta, k, size=4):
    # Symmetrize exp(i a x + i b y) with a+b=k and a<=b.
    # Exclude the constant for charge zero.
    a = k//2 - np.arange(size) - int(k == 0)
    pair = np.column_stack((a, k-a))
    rho = lambda j: ive(np.abs(j), beta)/ive(0, beta)
    u = pair[:, :, None, None]
    v = pair[None, None, :, :]
    average = lambda m: m.mean(axis=(1, 3))
    gram = average(rho(u-v))
    grad = average(u*v*rho(u-v))
    b = rho(pair).mean(axis=1)
    mean_grad = (pair*rho(pair[:, ::-1])).mean(axis=1)
    if k == 0:
        variance = gram - np.outer(b, b)
    else:
        variance = gram + 2*np.outer(b, b)/(1-rho(k))
        # Separate lower bounds in the proof.
        for mat in (4*grad-k*k*gram,
                    2*(grad+np.outer(mean_grad, mean_grad))-k*k*np.outer(b, b)):
            assert eigvalsh(mat)[0] > -1e-10
    energy = 2*(grad+np.outer(mean_grad, mean_grad))
    return eigvalsh(energy, variance)[0]


if __name__ == '__main__':
    print("beta  winding    even_lower  even_trial  even_upper  additive_lb  pair_lb  true_mass")
    for beta in (1, 2, 4, 6, 8, 12, 16, 32, 64):
        r = ive(1, beta)/ive(0, beta)
        lo = (1-r)/(4-2*r)
        hi = (1-r)/(1+r)
        val = min(trial(beta, k) for k in range(6))
        assert 1/(4*(beta+1)) <= lo <= val+1e-10 <= hi+2e-10
        mt = -log(r)
        lower = 2*asinh(1/(4*sqrt(beta*(beta+1))))
        pair_lb = log(1+1/(2*beta))
        assert max(lower, pair_lb) <= mt
        wind = winding(beta)
        if beta == 16:
            assert abs(wind/3.879e-11-1) < .001
        print(f"{beta:4d}  {wind:.3e} ", *(f"{x:.7f}" for x in
                                              (lo, val, hi, lower, pair_lb, mt)))
