"""E29–E32, standalone checks. The six-state certificate uses exact fractions."""
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
import numpy as np


def positive_definite(mat):
    # Symmetric exact elimination, no tolerance or eigenvalue rounding.
    assert (mat.T == mat).all()
    while mat.size:
        assert mat[0, 0] > 0
        mat = mat[1:, 1:] - np.outer(mat[1:, 0], mat[0, 1:])/mat[0, 0]


def bridge_corr(p, a, b, f):
    table = p[a, :, None]*p*p[None, :, b]
    assert table.sum() > 0
    table = table/table.sum()
    assert (table@f).sum() == (f@table).sum() == 0
    cov = f@table@f
    v1 = (f**2 @ table).sum()
    v2 = (table @ f**2).sum()
    return cov, v1, v2


def corridor():
    h = [0, 1, 2, 3, 2, 1]
    w = np.array([F(1, 10**i) for i in h])
    w /= w.sum()
    p = np.full((6, 6), F(0))
    for i in range(6):
        for j in (i-1, (i+1) % 6):
            p[i, j] = F(2, 5) if h[j] < h[i] else F(1, 25)
        p[i, i] = 1-p[i].sum()
    p += F(1, 10**6)*(w-p)
    assert (p > 0).all() and (p.sum(axis=1) == 1).all()
    positive_definite(np.diag(w)@p)
    f = np.array([0, 1, 1, 0, -1, -1], dtype=object)
    cov, u, v = bridge_corr(p, 3, 0, f)
    assert cov > 0 and cov**2 > F(99, 100)**2*u*v
    q = p@p
    den = np.full_like(p, F(0))
    num = den.copy()
    for a in range(6):
        nu = q[a]
        # diag(nu) M_a = P^t diag(P_a) P
        j = p.T@np.diag(p[a])@p
        assert (j.sum(axis=1) == nu).all()
        proj = np.outer(nu, nu)
        if a == 3:
            # Odd branch including only the two first steps from the top.
            g = np.array([0, 0, 1, 0, -1, 0], dtype=object)
            # Optimize Y reading via conditional mean of g(X) given Y.
            z = p.T@(p[a]*g)
            assert (p[a]@g) == 0
            assert (z*z/nu).sum() > F(4, 5)*(p[a]@(g*g))
        den += w[a]*(np.diag(nu)-proj)
        num += w[a]*(j@np.diag(1/nu)@j-proj)
    assert (num.sum(axis=1) == 0).all() and (den.sum(axis=1) == 0).all()
    positive_definite((F(9, 25)**2*den-num)[1:, 1:])
    print("Exact corridor certificate passed. Bridge sign correlation", float(cov)/sqrt(float(u*v)))
    return p.astype(float), w.astype(float)


def cost(p, w):
    q = p@p
    den = np.diag(w)-q.T@np.diag(w)@q
    num = np.zeros_like(p)
    for a in range(len(p)):
        j = p.T@np.diag(p[a])@p
        num += w[a]*((j/q[a])@j-np.outer(q[a], q[a]))
    from scipy.linalg import eigvalsh
    return eigvalsh(num[1:, 1:], den[1:, 1:])[-1]


def binary(p, w):
    for r in (.1, .6, .97):
        b = .5*np.array([[1+r, 1-r], [1-r, 1+r]])
        for a, z in product(range(2), repeat=2):
            m = b[a, :, None]*b*b[None, :, z]
            c = np.linalg.det(m)/sqrt(m.sum(axis=1).prod()*m.sum(axis=0).prod())
            np.testing.assert_allclose(c, r/(1+r*r))
        # E30 with exact latent bit of endpoint correlation sqrt(r).
        t = sqrt(r)
        x, y, j = np.array(list(product((-1., 1.), repeat=3))).T
        joint = (1+t*x*j)*(1+t*y*j)/8
        avg = t*t*(x+y)/(1+r)
        np.testing.assert_allclose(joint@avg**2, 2*r*r/(1+r))
        np.testing.assert_allclose(joint@(t*j-avg)**2, r*(1-r)/(1+r))
        # E32 tensorization and Gaussian decimation arithmetic.
        u = np.array([.5, .5])
        np.testing.assert_allclose(cost(np.kron(p, b), np.kron(w, u)),
                                   max(cost(p, w), cost(b, u)), rtol=1e-9)
        a0, b0 = (1+r*r)/r, 1.
        np.testing.assert_allclose((a0-2*b0*b0/a0)/(2*b0*b0/a0), (1+r**4)/(2*r*r))
    print("Binary bridge, Gaussian doubling, latent projection and tensorization passed")


def ward(d, rng):
    # A simple degree-2d graph, complete bipartite. Independent SO(3)
    # endpoint frames with inversion signs model the two link orientations.
    q = 2*d
    n = q*q
    k = np.zeros((3*n, 6*q))
    b = np.zeros_like(k)
    for e, (i, j) in enumerate(product(range(q), repeat=2)):
        r, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        k[3*e:3*e+3, 3*i:3*i+3] = np.eye(3)
        k[3*e:3*e+3, 3*(q+j):3*(q+j+1)] = -r
    a = rng.normal(size=3*n)
    z = a-k@np.linalg.lstsq(k, a, rcond=None)[0]
    z /= np.linalg.norm(z)
    for e in range(n):
        for j in range(2*q):
            ix = np.s_[3*e:3*e+3, 3*j:3*j+3]
            orient = k[ix]
            b[ix] = np.linalg.det(orient)*np.cross(orient.T, z[3*e:3*e+3]).T/2
    np.testing.assert_allclose(k.T@b, b.T@k, atol=1e-11)
    test = (b@k.T+k@b.T)/2
    np.testing.assert_allclose(np.sum(test**2), d)
    # Minimum symmetric Hessian satisfying H K = B.
    c = b@np.linalg.pinv(k)
    h = c+c.T-c.T@(k@np.linalg.pinv(k))
    np.testing.assert_allclose(h@k, b, atol=1e-10)
    np.testing.assert_allclose(h, h.T, atol=1e-10)
    np.testing.assert_allclose(np.sum(h*test), 1.)
    assert np.sum(h*h) >= 1/d-1e-10
    print("Degree", q, "Ward gain", round(np.sum(h*h), 7), "bound", 1/d)
    for _ in range(50):
        vel = rng.normal(size=(q, 3))
        value = 0.
        for i, j in combinations(range(q), 2):
            if i//2 == j//2:
                continue
            a, b = vel[i], vel[j]
            diff = (a-b)@(a-b)
            value += (diff+sqrt(diff**2+4*np.linalg.norm(np.cross(a, b))**2))/8
        assert 2*value <= (d/2+sqrt(d*(d-1)/2))*np.sum(vel**2)


if __name__ == "__main__":
    binary(*corridor())
    for dim in (3, 4):
        ward(dim, np.random.default_rng(3271+dim))
