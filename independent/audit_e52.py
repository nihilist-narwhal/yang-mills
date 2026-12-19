"""Independent checks of E52: (1) random falsification on rotor nodes; (2) rotor margin with mpmath."""
import numpy as np, mpmath as mp
from scipy.optimize import brentq
rng=np.random.default_rng(7)
l=np.arange(0,60); x=l*(l+1.); d=2*l+1.
def M(f):
    w=d*np.exp(-(f-f.min())); return (w*x).sum()/w.sum()
worst=np.inf; n=0
for trial in range(20000):
    # random nondecreasing concave profile on the nodes x: decreasing nonnegative slopes
    k=rng.integers(1,6); sl=np.sort(rng.exponential(rng.uniform(.05,3),size=len(x)-1))[::-1]
    if rng.random()<.5: sl=np.minimum.accumulate(sl*rng.uniform(.3,1,size=sl.size))
    f=np.concatenate([[0],np.cumsum(sl*np.diff(x))])
    mf=M(f)
    if not (0.05<mf<200): continue
    try: a=brentq(lambda a: M(a*x)-mf,1e-6,1e3)
    except ValueError: continue
    gap=M(2*a*x)-M(2*f); n+=1; worst=min(worst,gap/M(2*a*x))
print(f"(1) M(2f) <= M(2ax): {n} random concave profiles, min relative slack = {worst:.3e}")
mp.mp.dps=40
def m(t):
    s0=mp.nsum(lambda L:(2*L+1)*mp.e**(-t*L*(L+1)),[0,mp.inf]); s1=mp.nsum(lambda L:L*(L+1)*(2*L+1)*mp.e**(-t*L*(L+1)),[0,mp.inf])
    return s1/s0
tstar=mp.findroot(lambda t: m(t)-mp.mpf(9)/20,1.5)
ts=[mp.mpf(10)**e for e in np.linspace(-4,np.log10(float(tstar)),400)]+[tstar]
mins=min((m(t)-2*m(2*t)-mp.mpf(1)/3,t) for t in ts)
print(f"(2) m(t)=9/20 at t*={mp.nstr(tstar,8)};  min over (0,t*] of m(t)-2m(2t)-1/3 = {mp.nstr(mins[0],6)} at t={mp.nstr(mins[1],6)}")
print("    at t*:", mp.nstr(m(tstar)-2*m(2*tstar),10), "  small-t check vs 1/3+t/15 at t=1e-3:", mp.nstr(m(mp.mpf('1e-3'))-2*m(mp.mpf('2e-3')),12), mp.nstr(mp.mpf(1)/3+mp.mpf('1e-3')/15,12))
