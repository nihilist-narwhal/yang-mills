"""E58. Verify the first mixed coefficient with high-precision path sums."""
from fractions import Fraction as Q
from math import comb
import mpmath as mp


def coefficient(L):
    A=comb(2*L-1,L)
    B=sum(comb(k+L-2,k)*Q(3,5)**(L-k) for k in range(1,L+1))
    return 2*L*L*(10*L-6-4*(A+B))


def chain(W,L,sign,b):
    # Direct position-space Legendre sums. b_j=i_j/i_0.
    z=sum((2*j+1)*sign**j*u**W for j,u in enumerate(b))
    c=[mp.mpf(1)]
    for r in range(1,W):
        c.append(sum((j+1)*sign**j*(u**(W-r)*v**r+sign*v**(W-r)*u**r)
                     for j,(u,v) in enumerate(zip(b,b[1:])))/z)
    # Signed convolution modulo S^W=sign. Return trace of the L-th power.
    p=c
    for _ in range(L-1):
        q=[mp.mpf(0)]*W
        for i,u in enumerate(p):
            for j,v in enumerate(c):
                q[(i+j)%W]+=(sign if i+j>=W else 1)*u*v
        p=q
    return z,W*p[0]


def split(L,t):
    b=[mp.besseli(j+mp.mpf('.5'),3*t)/mp.besseli(mp.mpf('.5'),3*t)
       for j in range(13)]
    a,x=chain(L,L,1,b)
    d,y=chain(L,L,-1,b)
    _,w=chain(2*L,L,1,b)
    weight=d**(2*L)/(a**(2*L)+d**(2*L))
    return 2*weight*(y-x),w-2*((1-weight)*x+weight*y)


if __name__=='__main__':
    mp.mp.dps=210
    t=mp.mpf('1e-8')
    for L in range(2,11):
        s,r=split(L,t)
        a=-2*L*(comb(2*L,L)-2*L)
        c=coefficient(L)
        assert abs(s/t**L/a-1)<mp.mpf('1e-11')
        assert abs(r/t**(2*L)*c.denominator/c.numerator-1)<mp.mpf('1e-11')
        print(L,'matched',a,'residual',c,'numerical',mp.nstr(r/t**(2*L),14))
