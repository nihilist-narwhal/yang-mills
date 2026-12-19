"""Independent recomputation of E60 (1) and (2), written from the stated definitions
(E50 (4) for d,S; E59 for g), not from Codex's scripts."""
import numpy as np, math
def gds(H,W):
    x=np.sin(np.pi*np.arange(H)/H)**2; y=np.sin(np.pi*np.arange(W)/W)**2
    X,Y=np.meshgrid(x,y,indexing='ij'); den=X+Y; m=np.ones_like(den,bool); m[0,0]=False; V=H*W
    g=(1/(4*den[m])).sum()/V; d=(X[m]/den[m]).sum()/V; S=(X[m]*(1-X[m])/den[m]**2).sum()/V
    return np.array([g,d,S])
def limit(H,W,h=.5,n=200):
    g0,d0,s0=gds(H,2*W)-gds(H,W)
    u,wt=np.polynomial.legendre.leggauss(n); v=1-u*u; b=h*h+2*v; q=v/(12*H*W)
    A=(3*u*u-1)*g0-(1+u*u)/2*d0-u*u*s0
    t=np.linspace(0,20,40001)[:,None]; dt=t[1,0]-t[0,0]
    phi=np.exp(-t*t/(2*b))/np.sqrt(2*np.pi*b)
    R=(phi*(A+q*(1/b-t*t/b**2)))@(wt/2)               # stop-loss difference R(t)
    T=(phi*(t/b)*(A+q*(3/b-t*t/b**2)))@(wt/2)          # tail difference P(t) = -R'(t)
    trap=lambda f: dt*(f.sum()-f[0]/2-f[-1]/2)
    return dict(G=-(2*d0+s0)/3, signed=2*trap(R), tail=2*trap(t[:,0]*np.maximum(T,0)),
                SL=2*trap(np.maximum(R,0)), g0=g0,d0=d0,s0=s0)
print("H=32 table (E60 sec 2):  a, G*, signed, tail, stop-loss, 1/(18a)-SL")
for a in [.5,1,2]:
    r=limit(32,int(32*a)); print(f"  {a:<4} {r['G']:.5f} {r['signed']:.5f} {r['tail']:.5f} {r['SL']:.5f} {1/(18*a)-r['SL']:.5f}")
print("\nTall bound (2), W=H/2:  H, G*, g0, -s0, bound(2), actual SL")
worst={}
for H in list(range(4,34,2))+[48,64,128,256,512,1024]:
    r=limit(H,H//2); g0,d0,s0=r['g0'],r['d0'],r['s0']; p=max(g0+d0/2,0)
    bd=r['G']+2*p/3*math.sqrt(p/(3*g0-d0/2-s0))+1/(48*H*(H//2))
    assert d0<=0 and s0<=0 and g0>0, (H,g0,d0,s0)
    if H in (4,6,8,16,32,64,256,1024): print(f"  {H:5d} {r['G']:.5f} {g0:.5f} {-s0:.5f} {bd:.6f} {r['SL']:.5f}")
    key='4,6' if H<8 else ('8..30' if H<32 else '>=32'); worst[key]=max(worst.get(key,0),bd)
    if H>=32: assert r['G']<.041 and g0<.0285 and -s0>.084, H
print("max of bound (2):",{k:round(v,6) for k,v in worst.items()})
