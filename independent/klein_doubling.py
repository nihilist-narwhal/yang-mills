"""Subtracted doubling diagnostic D_L = log(r_2L/r_L) + beta (E_2L - E_L)."""
import subprocess, sys, math
import numpy as np
from numpy.polynomial.legendre import leggauss
from concurrent.futures import ThreadPoolExecutor

E = {2: 4.0, 4: 5.86868, 8: 6.18286, 16: 6.25815}   # relaxed minima (emin.py)
exe, nodes, sweeps, reps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
Ls = [int(x) for x in sys.argv[5].split(',')]
betas = [float(x) for x in sys.argv[6:]]
tt, ww = leggauss(nodes)

def task(job):
    beta, L, rep = job
    seed = 777 + rep * 1009 + L * 31 + int(beta * 1000) * 7
    data = f"{beta} {L} {nodes} {sweeps} {seed}\n" + "".join(
        f"{(z+1)/2} {p/2}\n" for z, p in zip(tt, ww))
    return float(subprocess.check_output([exe], input=data, text=True))

jobs = [(b, L, r) for b in betas for L in Ls for r in range(reps)]
with ThreadPoolExecutor(2) as pool:
    out = dict(zip(jobs, pool.map(task, jobs)))
print("beta  " + "  ".join(f"log r_{L:<2d}" for L in Ls) + "  |  " +
      "  ".join(f"log(r{2*L}/r{L})   D_{L}" for L in Ls[:-1]))
for b in betas:
    m = {L: np.mean([out[(b, L, r)] for r in range(reps)]) for L in Ls}
    e = {L: np.std([out[(b, L, r)] for r in range(reps)], ddof=1) / math.sqrt(reps) for L in Ls}
    row = f"{b:<5} " + "  ".join(f"{m[L]:7.3f}({e[L]:.3f})" for L in Ls) + "  |  "
    for L in Ls[:-1]:
        d = m[2*L] - m[L]; de = math.hypot(e[2*L], e[L])
        row += f"{d:+7.3f}({de:.3f}) {d + b*(E[2*L]-E[L]):+7.3f}   "
    print(row, flush=True)
