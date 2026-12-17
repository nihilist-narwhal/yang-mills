"""Rational cut identities and a floating-point Bessel convergence test."""
from fractions import Fraction as F
from itertools import combinations, product
from math import exp
from scipy.special import ive


def mul(a, b):
    w,x,y,z = a
    t,u,v,r = b
    return (w*t-x*u-y*v-z*r, w*u+x*t+y*r-z*v,
            w*v-x*r+y*t+z*u, w*r+x*v-y*u+z*t)


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


def s(a):
    return a[0]


def det(a,b,c):
    _,x,y,z = a
    _,u,v,w = b
    _,l,m,n = c
    return x*(v*n-w*m)+y*(w*l-u*n)+z*(u*m-v*l)


def read(p):
    return tuple(map(s,p)) + tuple(s(mul(a,inv(b))) for a,b in combinations(p,2))


def exact():
    # Quaternion group is an exact second-moment design on the 3-sphere.
    axes = [tuple(F(sign*(i==j)) for i in range(4))
            for j in range(4) for sign in (1,-1)]
    half = [tuple(F(i,2) for i in t) for t in product((-1,1),repeat=4)]
    extra = [tuple(F(x,5) for x in a)
             for a in [(3,4,0,0),(0,0,3,4),(4,0,3,0)]]
    for a in axes+half+extra:
        assert mul(a,inv(a)) == (1,0,0,0)
    count = 0
    # Verify Haar projection on a basis of unit vectors and mixed triples.
    for a,b,c in list(product(axes,repeat=3))+list(product(half[:4]+extra,repeat=3)):
        p = a,b,c
        assert read(p)==read(tuple(map(inv,p)))
        forward = s(mul(mul(a,c),inv(b)))
        reverse = s(mul(mul(inv(a),inv(c)),b))
        assert (forward-reverse)/2 == -det(a,b,c)
        value = sum(s(mul(x,a))*s(mul(mul(x,b),inv(c))) for x in axes)/8
        assert value == forward/4
        count += 1
    triples = list(product(axes,repeat=3))
    assert sum(det(*p)**2 for p in triples)/len(triples)==F(3,32)
    assert sum((s(a)*s(mul(b,inv(c))))**2
               for a,b,c in triples)/len(triples)==F(1,16)
    print("exact projection and reflection tests", count)
    # On a different finite set, check orbit labels by actual conjugations.
    allq = axes+half  # binary tetrahedral group
    assert all(mul(a,b) in allq for a,b in product(allq,repeat=2))
    plus = (axes[3],axes[5],axes[7])
    minus = tuple(map(inv,plus))
    assert read(plus)==read(minus) and det(*plus)==-det(*minus)!=0
    assert all(tuple(mul(mul(x,a),inv(x)) for a in plus)!=minus for x in allq)


def loss(beta,m):
    r1,r2 = (ive(n,beta)/ive(1,beta) for n in (2,3))
    return 3/32 * r1**(20*m)*(1-r2**m)**2


if __name__=='__main__':
    exact()
    print('beta       one step       beta/16 steps')
    for b in (16,64,256,1024,4096,16384):
        print(f'{b:5d}    {loss(b,1):.8e}    {loss(b,b//16):.8e}')
    limit = 3/32*exp(-30/16)*(1-exp(-4/16))**2
    print(f'limit                    {limit:.8e}')
    assert abs(loss(b,b//16)/limit-1)<1e-4
    # At beta=16 the sector ratio z is well resolved numerically.
    beta = 16
    for m in (1, 4, 16, 64, 128):
        z = (ive(3,beta)/ive(1,beta))**m
        full = (ive(2,beta)/ive(1,beta))**(20*m)*(1+3*z*z)/64
        relative = loss(beta,m)/(16*full)
        assert abs(relative-3/8*(1-z)**2/(1+3*z*z))<1e-14
        print('electric steps',m,'relative loss',relative)
    assert abs(relative-3/8)<1e-10
