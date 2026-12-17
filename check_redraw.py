"""Checks for redraw.md using exact state enumeration and numerical linear algebra."""
from itertools import product
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad


def finite_chain():
    # Periodic ferromagnetic chain. Condition on one spin and average the pin.
    n, b = 8, 2
    x = np.asarray(list(product((-1., 1.), repeat=n)))
    weight = np.exp(1.2*(x*np.roll(x, 1, axis=1)).sum(axis=1))
    weight /= weight.sum()
    root = np.sqrt(weight)
    eye = np.eye(len(x))
    A, B = np.zeros_like(eye), np.zeros_like(eye)
    D = []
    for j in range(n):
        box = {j, (j+1) % n} - {0}
        outside = sorted(set(range(n))-box)
        same = (x[:, None, outside] == x[None, :, outside]).all(-1)
        P = same*root[:, None]*root[None, :]/(same@weight)[:, None]
        d = eye-P
        np.testing.assert_allclose(d@d, d, atol=1.e-12)
        D.append(d)
        if 2 in box:
            B += d/b
        else:
            A += d/b
    L = A+B
    for j in range(n):
        d, e = D[j], D[(j+3) % n]
        np.testing.assert_allclose(d@e, e@d, atol=1.e-12)
    # In one dimension, at most five noncommuting neighbors including self.
    J = 5/b
    assert np.linalg.eigvalsh(L@L+J*L-B@B).min() > -1.e-11
    f, g = [root*(x[:, j]-x[:, 0]*(weight@(x[:, j]*x[:, 0]))) for j in (2, 6)]
    f /= np.linalg.norm(f)
    g /= np.linalg.norm(g)
    assert max(np.linalg.norm(A@f), np.linalg.norm(B@g)) < 1.e-12
    w, v = np.linalg.eigh(L)
    assert sum(w < 1.e-10) == 2
    for tau in (.01, .1, .5, 2.):
        high = v[:, w > tau]
        assert np.linalg.norm(high.T@f)**2 <= (1+J/tau)*np.linalg.norm(f-g)**2
    # Check weighted square identity for 5-site parents (discrete translations).
    weights = np.sin(np.arange(1, 5)*pi/5)
    W = np.asarray([np.roll(np.pad(weights, (0, 4)), i) for i in range(n)])
    M = W.T@W
    d = np.array([a@f/b for a in D])
    lhs = np.sum((W@d)**2)
    rhs = M[0, 0]*np.linalg.norm(L@f)**2 - np.sum((M[0, 0]-M)*(d@d.T))
    np.testing.assert_allclose(lhs, rhs, atol=1.e-12)
    # Integrated two-replica test. Pin zero modes are removed analytically.
    positive = w > 1.e-10
    e = w[positive]
    U = v[:, positive]
    a = (U.T@f)*np.exp(-e)
    density = U@(2*np.outer(a, a)/np.add.outer(e, e))@U.T
    np.testing.assert_allclose(np.sum(L*density), a@a, atol=1.e-12)
    np.testing.assert_allclose(np.sum((L@L)*density), e@(a*a), atol=1.e-12)
    # Undo the Haar probability similarity transform for a direct pair law.
    T = ((v*np.exp(-.7*w))@v.T)*root[None, :]/root[:, None]
    P = (eye-D[1])*root[None, :]/root[:, None]
    readout = f/root
    pairs = T.T@(weight[:, None]*(eye-P))@T
    evolved = root*(T@readout)
    np.testing.assert_allclose(readout@pairs@readout, np.linalg.norm(D[1]@evolved)**2)
    print('integrated block energy and two-copy identity passed')
    print('chain projections, commutations, spectral comparison and localization passed')


def constants():
    alpha = (2*sqrt(2)/pi)**4
    const = 32*pi**2/3
    assert abs(quad(lambda x: sqrt(2)*np.cos(pi*x), -.5, .5)[0]**4-alpha) < 1.e-13
    for b in (2, 11, 2000):
        a = 1+1/b
        row = 4*(2*a)**3*quad(lambda x: x*x, -a, a)[0]*pi**2/2
        np.testing.assert_allclose(row, const*a**6)
    for r, k in ((0, 9), (.05, 12), (.10, 22)):
        q = ((27/32)/(1-r))**4
        N = (16/9)**k
        lower = alpha**2*(1-1/N)**6/const
        assert q**k < lower
        tau = .25*(alpha**2*(1-1/N)**6/q**k-const)/(N-1)**2
        b = 1000
        bound = alpha**2*(1-1/N)**6/(const*(1+1/b)**6+tau*(N-1)**2)
        assert q**k < bound
        print(f'r {r:.2f} k {k} N {N:.2f} upper {q**k:.8f} lower {bound:.8f} tau {tau:.4g}')


if __name__ == '__main__':
    finite_chain()
    constants()
