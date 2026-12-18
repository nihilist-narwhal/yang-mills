import numpy as np, math
g=np.array([1,-1,-1.]); h=np.array([-1,1,-1.])
def nb(s):
    L=s.shape[0]
    r=np.roll(s,-1,0); r[L-1]=r[L-1]*g   # right neighbor across seam twisted by g
    l=np.roll(s,1,0);  l[0]=l[0]*g
    u=np.roll(s,-1,1); u[:,L-1]=u[:,L-1]*h
    d=np.roll(s,1,1);  d[:,0]=d[:,0]*h
    return r,l,u,d
def energy(s):
    r,_,u,_=nb(s); return float((1-(s*r).sum(-1)).sum()+(1-(s*u).sum(-1)).sum())
def relax(L,seed,iters):
    rng=np.random.default_rng(seed); s=rng.normal(size=(L,L,3)); s/=np.linalg.norm(s,axis=-1,keepdims=True)
    par=(np.add.outer(np.arange(L),np.arange(L))%2)
    for it in range(iters):
        for p in (0,1):
            r,l,u,d=nb(s); f=r+l+u+d; n=np.linalg.norm(f,axis=-1,keepdims=True)
            m=(par==p)[...,None]; s=np.where(m,f/np.maximum(n,1e-300),s)
    return energy(s)
for L in [2,3,4,6,8,12,16,24,32]:
    E=min(relax(L,k,int(60*L*L)+400) for k in range(6))
    print(L, f"{E:.5f}", f"(2pi-E)L^2={(2*math.pi-E)*L*L:.3f}", f"Fourier LB={L*L*(1-math.cos(math.pi/L)):.4f}")
