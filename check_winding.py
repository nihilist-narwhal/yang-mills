"""E54. Small-box certificates, winding support enumeration and anisotropy."""
from fractions import Fraction as Q
from itertools import product
from math import comb
import numpy as np


def bounds():
    # beta=1/2. The eigenvalue grids are rational for the exceptional boxes.
    G=[sum(Q((-1)**(j*x),1)/(1-Q(1,3)*((-1)**j+c))
           for c in (1,0,-1,0) for j in (0,1)) for x in (0,1)]
    assert G[1]/G[0]==Q(39,101)
    assert (G[1]/G[0]-Q(14,45))/3<Q(26,1000)
    c3=[Q(2),Q(5,2),Q(7,2),Q(4),Q(7,2),Q(5,2)]
    k3=sum(1/(2*(4*x**3-3*x-1)) for x in c3)
    assert k3==Q(9103,194400)<Q(47,1000)
    a=Q(27,100)
    assert (2-a)**2<3
    b=8*a**4/(1-a**4)**2
    assert b<Q(44,1000) and 2*b/3<Q(29,1000)
    print('L=3 bound',float(k3),'L>=4',float(b),'plateau',float(2*b/3))


def supports(L):
    # At order 2L there must be one edge through every x and y cut.
    # Count by degree constraints instead of counting monotone words.
    def edge(i,j):
        return (1<<i)+(1<<j)
    h=[[edge(y*L+x,y*L+(x+1)%L) for y in range(L)] for x in range(L)]
    v=[[edge(y*L+x,((y+1)%L)*L+x) for x in range(L)] for y in range(L)]
    def mask(edges):
        s=0
        for e in edges:
            s ^= e
        return s
    a=b=0
    for rows in product(*h):
        for cols in product(*v):
            if mask(rows)!=mask(cols):
                continue
            union=0
            for e in rows+cols:
                union|=e
            if union.bit_count()==2*L:
                a+=1
            else:
                b+=1
    assert a==L*(comb(2*L,L)-2*L) and b==L*L
    print('L',L,'simple',a,'crosses',b,'B1 coefficient',-2*a)
    if L>=3:
        for r in range(1,L):
            n=sum(mask((rows[0],rows[r])+cols)==0 for rows in h
                  for cols in product(*v))
            assert n==2*L


def anisotropy(L,gamma):
    def coeff(M):
        x=np.sin(np.arange(L)*np.pi/L)[:,None]**2
        y=np.sin(np.arange(M)*np.pi/M)[None,:]**2
        d=x+gamma*y
        d[0,0]=1
        return (2*x/d+x*(1-x)/d**2).mean()/3
    return coeff(L)-coeff(2*L)


if __name__=='__main__':
    bounds()
    for L in (2,3,4):
        supports(L)
    for g in (.1,.5,1.,2.,10.,100.,400.,1e9):
        print('L=32 gamma',g,'B1',anisotropy(32,g))
    for L in (2,3,4,32):
        np.testing.assert_allclose(anisotropy(L,1e10),(L-1)*(L+4)/(18*L*L),atol=1e-8)
