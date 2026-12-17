"""E37 polynomial and Hermite checks, and numerical finite-box bounds."""
from fractions import Fraction as F
from itertools import product
from math import log, sqrt
import math
import numpy as np
from numpy.polynomial import Polynomial as Poly


def upper(x):
    return x**4*(3+x)/((1+x)**3*(1+x*x))


def polynomial():
    y = Poly([0, 1])
    lhs = (1+y**4)**3*(1+y**8)-y**2*(3+y**4)*(1+y**7)**2
    rhs = (1-y)**2*(2*y**9*(1-y**2)+4*y**8+1-y**4+2*y*(1-y**2))
    assert np.all((lhs-rhs).coef == 0)
    for count in range(2, 7):
        for a in product((F(1, 5), F(2, 3), F(9, 10)), repeat=count):
            # a_i = r_i^2. Sum of tilted Bernoulli coefficients without empty set.
            empty = math.prod(x*x for x in a)
            num = math.prod(x*x+(1-x*x)*(x/(1+x))**2 for x in a)-empty
            bound = upper(max(a))
            assert num <= bound*(1-empty)
            if count == 2 and a[0] == a[1]:
                assert num == bound*(1-empty)
    print('Polynomial identity and rational Hermite checks passed')


def cube(m):
    # Two nonzero indices have multiplicity one, three have multiplicity two.
    ell = 4*np.sin(np.arange(1, m)*np.pi/(2*m))**2
    pair = ell[None, :]+ell[:, None]
    x = np.exp(-2*np.arccosh(1+ell[0]))
    def sums(lam):
        c = np.exp(-2*np.arccosh(1+.5*lam))
        return np.array([c.size, c.sum(), (c*c).sum()])
    n, s1, s2 = 3*sums(pair)+2*sum(sums(pair+v) for v in ell)-np.array([1, x, x*x])
    assert n == 3*(m-1)**2+2*(m-1)**3-1
    # Each reference vector contributes centered outer product C.
    # Wick: E||C||^2 = 9+3c^2, E(tr C)^2 = 3+3c^2, E tr(C^2) = 3+9c^2.
    b = 2*x*x/(1+x)**2
    loss = b*b*((9+6*x*x)*n+(3+12*x*x)*s2)/s1**2
    lo = max((x*x/(1+x*x))**2, upper(x)-loss/(6*(1-x**4)))
    hi = upper(x)
    ratio = lambda c: .5*log((1-sqrt(c))/sqrt(c))/(-log(x))
    assert 7/8-1e-10 <= ratio(hi) <= ratio(lo)+1e-10 <= 1.000001
    print(f'{m:4d}  {ratio(hi):.8f}  {ratio(lo):.8f}')
    return ratio(lo)


if __name__ == '__main__':
    polynomial()
    print('side  lower      upper  (mass ratio, stride one)')
    for side in [4, 8, 16, 32, 64, 128, 256]:
        last = cube(side)
    assert last < .91
