"""E55 estimates. Margins from sampled inputs are diagnostics only."""
from collections import defaultdict
from math import asinh, exp, hypot, sqrt
from pathlib import Path
import numpy as np
from scipy.special import ive


def charge_tail(h,w,b,K):
    # Upper bound on the cold Casimir moment beyond sector K.
    a=b*w
    m=K+1
    q=exp(-h*(m*asinh(m/a)-hypot(a,m)+a))
    r=exp(-h*asinh(m/a))
    return q*((2*m+1)*m*(m+1)+6*r*(m*m/(1-r)+2*m/(1-r)**2+(1+r)/(1-r)**3))


def stiffness(q):
    return 2*q@np.arange(len(q))**2/(2*q.sum()-1)


def compare(a,c,b,w,*,length=None,noisy=False):
    # length is the initial twist length H. E55 used W=2H.
    length=w//2 if length is None else length
    scale=2*length/w
    k={1.:6,1.5:6,2.:8,3.:10,4.:12}[b]
    j=np.arange(k+1)
    x=j*(j+1)
    d=2*j+1
    hot=-np.diff(a)[:k+1]
    cold=-np.diff(c)[:k+1]
    assert hot.min()>0 and (noisy or cold.min()>0)
    # Only hot weights enter logarithms. The cold estimator may be
    # signed in noisy sectors. Its plug-in output is diagnostic only.
    u=-np.diff(np.log(hot))/np.diff(x)
    s=np.maximum.accumulate(u[::-1])[::-1]
    assert s[-1]>0
    f=np.cumsum(np.r_[0,s*np.diff(x)])
    P=d*np.exp(-2*f)
    P/=P.sum()
    kernel=np.cumsum(P)[:-1]*(P@x)-np.cumsum(P*x)[:-1]
    ratio=cold*np.exp(2*f)
    bad=kernel@np.maximum(0,np.diff(ratio))/(ratio@P)
    # The linear continuation has decreasing successive moment ratios.
    m=k+1
    lead=(2*m+1)*m*(m+1)*exp(-f[-1]-s[-1]*2*m)
    r=(2*m+3)*(m+2)/((2*m+1)*m)*exp(-s[-1]*(2*m+2))
    assert r<1
    ref=lead/(1-r)/sum(d*np.exp(-f))
    tail=charge_tail(2*length,w,b,k)
    return np.array([stiffness(a),scale*(stiffness(a)/2-stiffness(c)),
                     scale*(1/18-(ref+2*(bad+tail))/6),bad,ref,tail,u[0],u[1]])


def bessel_check():
    for a in [.2,1,6,12,32,64]:
        v=0
        z=[]
        for m in range(24+32+int(a),0,-1):
            v=a/(2*m+a*v)
            if m<=24:
                z.append(v)
        np.testing.assert_allclose(np.cumprod(z[::-1]),ive(np.arange(1,25),a)/ive(0,a),
                                   rtol=1e-12,atol=0)


if __name__=='__main__':
    bessel_check()
    samples=defaultdict(list)
    for row in np.loadtxt(Path('columns.txt')):
        h,w,b,n,seed=row[:5]
        samples[h,w,b].append(row[5:])
    print('W beta | Y_H, parallel loss B, diagnostic margin (delete-one SE) | weighted penalty, reference tail, actual tail bound, u1, u2')
    for h,w,b in sorted(samples):
        if w!=2*h:
            continue
        a,c=[np.array(samples[t,w,b]) for t in [h,w]]
        assert a.shape==c.shape==(8,25)
        vals=compare(a.mean(0),c.mean(0),b,w)
        loo=np.array([compare(np.delete(a,i,0).mean(0),np.delete(c,i,0).mean(0),b,w)
                      for i in range(8)])
        err=loo.std(0)*sqrt(7)
        print(int(w),b,'|',*(f'{v:.5f}({e:.5f})' for v,e in zip(vals[:3],err[:3])),
              '|',*(f'{v:.6f}' for v in vals[3:]))
        if w==4 and b==1.:
            np.testing.assert_allclose(vals[6:],[.36379958,.38926192],atol=.01)
    print('W beta | B1 (gain on widening), SE')
    for h,w,b in sorted(samples):
        if w!=2*h or (h,h,b) not in samples:
            continue
        a,c=[np.array(samples[h,t,b]) for t in [h,w]]
        z=[stiffness(y)/2-stiffness(x) for x,y in zip(a,c)]
        print(int(w),b,'|',f'{np.mean(z):+.5f}',f'{np.std(z)/sqrt(7):.5f}')
