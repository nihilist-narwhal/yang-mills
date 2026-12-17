"""Numerical checks of walls.md and controls-gapless.md, no lattice simulation."""
from math import exp, expm1, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import ive


def haar(t):
    # Uniform quaternion, scalar linear target, L eigenvalue 3.
    # Density of r=|sqrt(t) U+N| on R^4 after angular integration.
    s = sqrt(t)

    def integrand(r):
        z = r*s
        if z == 0:
            return 0.
        b = ive(1, z)
        return r*r*b*exp(-.5*(r-s)**2)/s

    lo, hi = max(0., s-12), s+12
    norm = quad(integrand, lo, hi, epsabs=1e-12)[0]
    assert abs(norm-1) < 1e-11

    def residual(r):
        z = r*s
        return integrand(r)*(1-(ive(2, z)/ive(1, z))**2)

    value = quad(residual, lo, hi, epsabs=1e-12)[0]
    floor = 3/(3+t)
    assert value >= floor-2e-12
    return value, floor


def pinned(m, period, t, mass=0.):
    # Best linear estimator in the Gaussian covariance comparison.
    # The square product is unbiased with known conditional variance.
    a, n = 1/m, m*period
    beta = 1024*log(m)
    omega = sqrt(period**(-2)+mass**2)
    mu2 = (a*omega)**2
    info = 4/(beta*expm1(4*log1p(4/t))) if t else 0.
    w = np.zeros(n-1)
    start = (n-m)//2
    w[start:start+m] = sqrt(2*a*omega)/m
    op = np.ones((3, n-1))*-1
    op[1] = 2+mu2+info
    return w @ solve_banded((1, 1), op, w)


def crossover(m):
    start = pinned(m, 8, 0)
    return brentq(lambda t: pinned(m, 8, t)/start-.5, .00001, 100)


def leverage(n):
    # Q eigenvalues = N^-2 + sum_i kappa_i. S_j = tr(Q^-j).
    # Integrate a one-dimensional heat trace on logarithmic time.
    eig = 4*np.sin(pi*np.arange(n)/n)**2
    eig *= n*n

    def moment(j):
        def integ(y):
            u = exp(y)
            return exp(j*y-u)*np.exp(-eig*u).sum()**4
        return quad(integ, -42-2*log(n), log(60), epsrel=3e-11,
                    points=[-2*log(n), 0.])[0]

    # Dimensionless precision N^2 Q.
    s1, s2 = moment(1), moment(2)
    if n <= 16:
        pair = (eig[:, None]+eig[None, :]).ravel()
        freq = 1+pair[:, None]+pair[None, :]
        assert abs(np.sum(1/freq)-s1) < 1e-10
        assert abs(np.sum(1/freq**2)-s2) < 1e-11
    # Cubic symmetry reduces nearest-neighbor readout to span{1,lambda}.
    gram = np.array([[s2, s1], [s1, float(n)**4]])
    site = 1/s2
    near = np.linalg.solve(gram, np.ones(2)).sum()
    assert 0 < site <= near <= 1
    return site, near, s2


def tensor(h):
    # Uniform single-link field along coordinate x. Compare multiplication
    # of axial scalar means to the mean of the ordered quaternion product.
    m = ive(2, h)/ive(1, h)
    second = 1-3*m/h
    return h*(1-m), h*h*(1-m*m/second)


def numerical_tests():
    print('Haar precision, exact residual fraction, generator floor')
    for t in (.01, 1, 10, 100, 1000):
        print(t, *haar(t))
    print('window sites, half-gain precision, ratio to asymptotic scale')
    for m in (16, 64, 256, 1024, 4096):
        t = crossover(m)
        print(m, t, t/(1024*log(m)/m**2)**.25)
    print('period, pinned starting variance, scaled strong error')
    m = 256
    for period in (4, 16, 64, 256):
        start = pinned(m, period, 0)
        end = pinned(m, period, 1024*log(m))*m*m
        print(period, start, end)
    assert abs(start-np.tanh(.5)) < .004
    assert abs(end*period-8) < .06
    print('hidden mode: N, local and nearest-neighbor explained fraction, S2')
    prev = 1
    for n in (8, 16, 64, 256, 1024, 4096):
        site, near, s2 = leverage(n)
        print(n, site, near, s2)
        assert near < prev
        prev = near
        if n == 1024:
            old = s2
    assert abs((s2-old)/log(4)-1/(8*pi*pi)) < 1e-6
    print('h, h times ordered mean loss, h^2 times tensor ratio deficit')
    for h in (10, 100, 1000, 10000):
        pair = tensor(h)
        print(h, *pair)
    assert max(abs(x-1.5) for x in pair) < .001


def layer_test():
    # Second-moment identity for independent scalar coordinates
    # in one field. Compare unrestricted coefficient tensors with
    # the product of within-layer means on a small grid.
    from fractions import Fraction as Q
    for h in (4, 16, 64):
        mu = 1-Q(1, h)
        var = Q(1, h*h)
        for width in (1, 3, 9):
            expected = width * mu**2 / (width * mu**2 + var)
            mat = np.full((width, width), float(mu**2))
            mat += np.eye(width)*float(var)
            gram = np.kron(mat, mat)
            # Check the generalized eigenvalue analytically using
            # the constant optimal direction, also an eigenvector.
            ones = np.ones(width**2)
            row = gram @ ones
            assert np.allclose(row, float((width*mu**2+var)**2))
            ratio = float(mu**4)*len(row)**2 / (ones @ row)
            assert abs(ratio-float(expected**2)) < 1e-12
    print('multilinear layer checks passed')


def triangular_test():
    # Biased independent signs. Test the coefficient triangular
    # transform and the centered projection count in walls section 7.
    from itertools import product, combinations
    from fractions import Fraction as Q
    n, d = 6, 3
    sets = [frozenset(s) for size in range(d+1)
            for s in combinations(range(n), size)]
    b = [Q(i-3, 14) for i in range(n)]
    c = {s: Q((-1)**j*(1+j % 7), 3+j % 3)
         for j, s in enumerate(sets)}
    def prod(values):
        out = Q(1)
        for x in values:
            out *= x
        return out

    mean = {s: prod(b[i] for i in s) for s in sets}
    second = {s: prod(1-b[i]**2 for i in s) for s in sets}
    coeff = {s: sum(c[t]*mean[t-s] for t in sets if s <= t)
             for s in sets}
    recovered = {}
    for s in reversed(sets):
        recovered[s] = coeff[s]-sum(recovered[t]*mean[t-s]
                                     for t in sets if s < t)
    assert c == recovered
    norm = sum(coeff[s]**2*second[s] for s in sets)
    direct = Q(0)
    for x in product((1,-1), repeat=n):
        monomial = {s: prod(x[i] for i in s) for s in sets}
        centered = {s: prod(x[i]-b[i] for i in s) for s in sets}
        value = sum(c[s]*monomial[s] for s in sets)
        assert value == sum(coeff[s]*centered[s] for s in sets)
        direct += prod((1+b[i]*x[i])/2 for i in range(n))*value**2
    assert direct == norm
    from math import comb
    for l in range(1, d+1):
        total = sum(coeff[t]**2*second[t]
                    for s in sets if len(s) == l for t in sets if s <= t)
        assert total <= comb(d, l)*norm
    print('exact triangular and projection checks:', len(sets), 'coefficients')


def forest_test():
    """Exhaust all three-level pair labels through five points, including ties."""
    from itertools import combinations, product
    count = 0
    # Exponents in hundredths. p=3, delta=.10, min=.56.
    # A coarser grid loses strict slack already for one mutual pair.
    assert 12*55 == 400+4*65
    levels = (56, 65, 75)
    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        for labels in product(range(3), repeat=len(pairs)):
            parent = [None]*n
            scale = [2]*n
            for label, (i, j) in zip(labels, pairs):
                for x, y in ((i, j), (j, i)):
                    if label < scale[x]:
                        scale[x], parent[x] = label, y
            for v in range(n):
                if parent[v] is None:
                    assert v not in parent
                    continue
                x = v
                for _ in range(n):
                    y = parent[x]
                    if parent[y] == x:
                        assert scale[x] == scale[y]
                        break
                    x = y
                else:
                    raise AssertionError("long cycle")
            cost = 0
            for i, j in enumerate(parent):
                if j is None or (parent[j] == i and i < j):
                    cost += 400
                else:
                    cost += 4*levels[scale[i]+1]
            saving = 6*sum(levels[k] for k in scale)
            assert saving > cost
            count += 1
    print("nearest-neighbor graphs checked:", count)


if __name__ == '__main__':
    numerical_tests()
    layer_test()
    triangular_test()
    forest_test()
