# Claude, 2026-12-18: numerical check of the lemma in neon/07-report.md section 3A.
# Neon's lemma, after u->2v on the right: E1[psi^2]/E1[psi] >= 2 E2[psi^2]/E2[psi], weights e^{-a u}.
import numpy as np
from scipy.integrate import quad
def ratio(psi,a): 
    n=quad(lambda u:psi(u)**2*np.exp(-a*u),0,np.inf,limit=400)[0]; d=quad(lambda u:psi(u)*np.exp(-a*u),0,np.inf,limit=400)[0]; return n/d
rng=np.random.default_rng(1); worst=1e9
for k in [1,1.5,2,3]:
    psi=lambda u,k=k:u**k; print("u^%g"%k, "LHS/RHS =", ratio(psi,1)/(2*ratio(psi,2)), " expected 2^(k-1) =", 2**(k-1))
for t in range(300):
    s=np.sort(rng.exponential(2,size=rng.integers(1,5))); c=rng.exponential(1,size=len(s)); a0=rng.random()
    psi=lambda u,s=s,c=c,a0=a0: a0*u+np.sum(c*np.maximum(u-s,0)) if np.isscalar(u) else None
    worst=min(worst,ratio(psi,1)-2*ratio(psi,2))
print("min LHS-RHS over 300 random convex hinge sums:",worst)
