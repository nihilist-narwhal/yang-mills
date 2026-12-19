"""Independent 2x2 Klein ratio r_2 = Z(g,h)/Z(I,h) (Claude).
Convention (E47/E48): one bond per positive direction per site, so on L=2 each neighbour pair has two bonds,
one of them through the seam. g=diag(1,-1,-1) on the x-seam, h=diag(-1,1,-1) on the y-seam.
Sites a=(0,0), b=(1,0), c=(0,1), d=(1,1).
 (A) brute-force Monte Carlo from the definition (no reduction);
 (B) quadrature after integrating b and c exactly (E[e^{k.n}] = sinh|k|/|k| for uniform n)."""
import numpy as np
g=np.array([1,-1,-1.]); h=np.array([-1,1,-1.]); I=np.ones(3)
def energy(a,b,c,d,G,Hh):
    dot=lambda u,v: (u*v).sum(-1)
    return (dot(a,b)+dot(b,G*a)      # x-bonds in row 0: a->b, b->(seam) G a
           +dot(c,d)+dot(d,G*c)      # row 1
           +dot(a,c)+dot(c,Hh*a)     # y-bonds column 0: a->c, c->(seam) H a
           +dot(b,d)+dot(d,Hh*b))    # column 1
def sphere(n,rng):
    v=rng.normal(size=(n,3)); return v/np.linalg.norm(v,axis=1,keepdims=True)
def brute(beta,N=500_000,chunks=120,seed=1):
    rng=np.random.default_rng(seed); num=[];den=[]
    for _ in range(chunks):
        a,b,c,d=(sphere(N,rng) for _ in range(4))
        num.append(np.exp(beta*energy(a,b,c,d,g,h)).mean()); den.append(np.exp(beta*energy(a,b,c,d,I,h)).mean())
    num,den=np.array(num),np.array(den); r=num.mean()/den.mean()
    # delta-method error of the ratio across chunks
    se=np.std(num/den.mean()-r*den/den.mean(),ddof=1)/np.sqrt(chunks)
    return r,se
def quad(beta,n=64,chunk=256):
    ct,wt=np.polynomial.legendre.leggauss(n); ph=2*np.pi*(np.arange(2*n)+.5)/(2*n)
    st=np.sqrt(1-ct*ct); P=np.stack([np.outer(st,np.cos(ph)).ravel(),np.outer(st,np.sin(ph)).ravel(),np.repeat(ct,2*n)],1)
    w=np.repeat(wt,2*n)*(np.pi/n)/(4*np.pi)
    s=lambda r: np.where(r<1e-12,1.0,np.sinh(r)/np.maximum(r,1e-300))
    Zn=Zd=0.0
    for i in range(0,len(P),chunk):
        A=P[i:i+chunk,None,:]; D=P[None,:,:]; W=w[i:i+chunk,None]*w[None,:]
        # numerator: b sees x-field 2*beta*a_x and y-field 2*beta*d_y; c sees 2*beta*d_x and 2*beta*a_y
        Zn+=(W*s(2*beta*np.hypot(A[...,0],D[...,1]))*s(2*beta*np.hypot(D[...,0],A[...,1]))).sum()
        # denominator: b sees 2*beta*(a + d_y e2); c sees 2*beta*(d + a_y e2)
        nb=np.sqrt(A[...,0]**2+(A[...,1]+D[...,1])**2+A[...,2]**2); nc=np.sqrt(D[...,0]**2+(D[...,1]+A[...,1])**2+D[...,2]**2)
        Zd+=(W*s(2*beta*nb)*s(2*beta*nc)).sum()
    return Zn/Zd
codex={.5:.7965510366,.8:.5503694440,1:.3881628578,1.5:.1168255459,2:.0250076893}
neon={.5:.7992,.8:.5504,1:.3867,1.5:.1168,2:.02501}
print("beta  quad(n=48)        quad(n=64)       brute-force MC        Codex (certified)   Neon")
for be in [.5,.8,1,1.5,2]:
    q1=quad(be,48); q2=quad(be,64); r,se=brute(be) if be<=1 else (np.nan,np.nan)
    print(f"{be:<5} {q1:.10f}  {q2:.10f}  {r:.5f} ± {se:.5f}   {codex[be]:.10f}   {neon[be]}")
