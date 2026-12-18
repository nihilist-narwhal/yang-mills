"""E49–50. Rational enclosures for the XY determinant and square current sums."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, pi, log


def bracket_atan(a):
    p = sum(Q((-1)**k, (2*k+1)*a**(2*k+1)) for k in range(16))
    return p, p + Q(1, 33*a**33)


a, b = bracket_atan(5)
c, d = bracket_atan(239)
lo, hi = 16*a-4*d, 16*b-4*c
D = 10**16
assert Q(31415926,10**7)<lo<hi<Q(31415927,10**7)


@lru_cache(None)
def grid(L):
    # Rounded outward to keep the rational sums small.
    def sin_bounds(j):
        if j == 0:
            return 0, 0
        if 2*j == L:
            return D, D
        def series(x, n):
            return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(n))
        x = series(lo*j/L, 12)
        y = series(hi*j/L, 13)
        assert 0 < x < y < 1
        return int(D*x*x), int(D*y*y)+1
    half = [sin_bounds(j) for j in range(L//2+1)]
    return [half[min(i,L-i)] for i in range(L)]


def current(L):
    low = high = 0
    for x, X in grid(L):
        if not x:
            continue
        for y, Y in grid(L):
            low += D*x*(D-X)//(X+Y)**2
            high += D*X*(D-x)//(x+y)**2+1
    return Q(low,D*L*L), Q(high,D*L*L)


def xy_product(L):
    # Product of twisted eigenvalues divided by periodic eigenvalues.
    a, A = grid(2*L)[1]
    low = high = Q(1)
    for x, X in grid(L):
        if not x:
            continue
        for y, Y in grid(L):
            low *= 1-Q(2*A*X,D*(X+y))
            high *= 1-Q(2*a*x,D*(x+Y))
    return low, high


def spectrum(L, M):
    import numpy as np
    x = np.sin(pi*np.arange(L)/L)[None,:]**2
    y = np.sin(pi*np.arange(M)/M)[:,None]**2
    z = x+y
    z[0,0] = 1
    return (2*x/z+x*(1-x)/z**2).mean()/3


def collision_test():
    # SO(2) rotor transfer with weights e^{-0.17 m^2}, truncated symmetrically.
    import numpy as np
    m = np.arange(-12,13)
    p = np.exp(-.17*m*m)
    p /= p.sum()
    v = ((m[:,None]+m[None,:])/2)**2
    a = np.outer(p,p)
    np.testing.assert_allclose((v*a).sum(), p@(m*m)/2)
    np.testing.assert_allclose(np.trace(v*a)/np.trace(a), (p*p)@(m*m)/(p@p))


def spin_test():
    # E51, arbitrary parity-preserving transfer in its eigenbasis.
    import numpy as np
    rng = np.random.default_rng(25131)
    for L in range(2,21):
        v = rng.uniform(.1,1.,size=11)
        v[5:] *= .8
        p = (v[5:]**L).sum()/(v**L).sum()
        f = np.zeros((11,11))
        f[:5,5:] = rng.normal(size=(5,6))
        f = f+f.T
        f /= np.linalg.norm(f,ord=2)
        for t in np.arange(.5,L/2+.1,.5):
            corr = (v**(L-t))@(f*f)@(v**t)/(v**L).sum()
            assert 0 <= corr <= (4*p*(1-p))**(t/L)+1e-14


if __name__ == '__main__':
    collision_test()
    spin_test()
    for L in (4,8):
        l, h = xy_product(L)
        ll, hh = xy_product(2*L)
        if L == 4:
            assert h < ll
        else:
            assert l > hh
        print('limiting XY gain', L, .5*log(float(l/hh)), .5*log(float(h/ll)))
    for L in range(2,16):
        l, h = current(L)
        ll, hh = current(2*L)
        assert ll-h > Q(1,5)
        print('S increase',L,float(ll-h),float(hh-l))
    print('L    A     B     total loss (N=3, beta to infinity)')
    for L in (2,3,4,8,16,32,128,512):
        x,y,z = spectrum(L,L),spectrum(L,2*L),spectrum(2*L,2*L)
        print(L,*(f'{v:.7f}' for v in (y-x,z-y,z-x)))
