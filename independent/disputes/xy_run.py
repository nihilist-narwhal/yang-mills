"""Corrected XY doubling gain D = log(r_2L/r_L) + beta*(E_2L - E_L), E_L = L^2 (1 - cos(pi/L)) (E49)."""
import subprocess, sys, math, numpy as np
from concurrent.futures import ThreadPoolExecutor
exe=sys.argv[1]; nodes=int(sys.argv[2]); sweeps=int(sys.argv[3]); reps=int(sys.argv[4]); wind=int(sys.argv[5])
betas=[float(b) for b in sys.argv[6:]]
z,wz=np.polynomial.legendre.leggauss(nodes); t=(z+1)/2; w=wz/2
E=lambda L: L*L*(1-math.cos(math.pi/L))
def run(job):
    b,L,r=job; data=f"{b} {L} {nodes} {sweeps} {9001+r*97+L*13+int(b*100)} {wind}\n"+"".join(f"{a} {c}\n" for a,c in zip(t,w))
    return float(subprocess.check_output([exe],input=data,text=True))
jobs=[(b,L,r) for b in betas for L in (4,8) for r in range(reps)]
with ThreadPoolExecutor(2) as ex: out=dict(zip(jobs,ex.map(run,jobs)))
print(f"winding moves = {bool(wind)}")
print("beta  log r_4        log r_8        raw gain       corrected D     exp(D)")
for b in betas:
    l4=np.array([out[(b,4,r)] for r in range(reps)]); l8=np.array([out[(b,8,r)] for r in range(reps)])
    raw=l8-l4; D=raw+b*(E(8)-E(4)); se=lambda v: v.std(ddof=1)/math.sqrt(len(v))
    print(f"{b:<5} {l4.mean():9.4f}({se(l4):.4f}) {l8.mean():9.4f}({se(l8):.4f}) {raw.mean():8.4f}({se(raw):.4f}) {D.mean():8.4f}({se(D):.4f})  {math.exp(D.mean()):.3f}")
