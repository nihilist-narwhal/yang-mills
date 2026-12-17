"""Certify common-neighbor erasure on a continuous Wilson square.

SciPy searches for a positive tensor. Every bound accepting it is rational.
Run with assertions enabled. Arguments of the certificate are exact rationals.
"""
from fractions import Fraction as F
from math import comb, factorial
import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def search(mu, pair):
    """Untrusted numerical LP. Variables have indices (i,k,j) with i<=k."""
    n = len(mu)
    w = np.array(mu, float)
    a, b = np.triu_indices(n)
    ns = len(a)
    i, k, j = np.repeat(a, n), np.repeat(b, n), np.tile(np.arange(n), ns)
    cols = np.arange(len(i))
    off = (i != k)
    rows = np.r_[cols//n, ns+i*n+j, ns+k[off]*n+j[off]]
    indices = np.r_[cols, cols, cols[off]]
    vals = np.r_[w[j], w[k], w[i[off]]]
    A = sparse.coo_matrix((vals, (rows, indices)), shape=(ns+n*n, len(i))).tocsr()
    rhs = np.r_[np.ones(ns), np.array(pair, float).ravel()]
    # Shift all variables up by a common margin and maximize it.
    A = sparse.hstack([A, np.ones((len(rhs), 1))])
    fit = linprog(np.r_[np.zeros(len(i)), -1], A_eq=A, b_eq=rhs, bounds=(0, None),
                  method='highs', options={'primal_feasibility_tolerance': 1e-9})
    if not fit.success:
        raise ValueError(fit.message)
    t = np.zeros((n, n, n), dtype=object)
    for x, y, z, v in zip(i, j, k, fit.x[:-1]):
        t[x, y, z] = t[z, y, x] = F(round((v+fit.x[-1])*10**12), 10**12)
    return t


def cheb(n, k, i):
    """Bernstein coefficient of U_k(2t-1) in degree n."""
    return F(sum((-1)**(k-j)*comb(2*k+2, 2*j+1)*comb(n-k, i-j)
                 for j in range(max(0, i-n+k), min(k, i)+1)), 2*comb(n, i))


def bessel(b, j, N=80):
    terms = [(b/2)**(2*k+j)/(factorial(k)*factorial(k+j)) for k in range(N+1)]
    r = (b/2)**2/((N+1)*(N+j+1))
    assert r < 1
    return sum(terms), sum(terms)+terms[-1]*r/(1-r)


def electric(b, n):
    bounds = [bessel(b, j) for j in range(n+3)]
    def multiplier(j):
        return ((bounds[j][0]/bounds[1][1])**4, (bounds[j][1]/bounds[1][0])**4)
    coeff, err = [], F(0)
    for j in range(1, n+2):
        lo, hi = multiplier(j)
        v = F(round(lo*10**32), 10**32)
        coeff.append(v)
        err += j*j*max(abs(lo-v), abs(hi-v))
    j = n+2
    r = F((j+1)**2, j*j)*(b/(2*(j+1)))**4
    assert r < 1
    err += j*j*multiplier(j)[1]/(1-r)
    U = np.array([[cheb(n, k, i) for i in range(n+1)] for k in range(n+1)], dtype=object)
    C = (U.T*np.array(coeff, dtype=object))@U
    assert C.min() > err
    return C, err


def moments(bm, n, degree=100):
    # E(t)=Taylor polynomial for exp(2*bm*t). M_ij=int B_i B_j E dHaar.
    r = 2*bm/(degree+2)
    assert r < 1
    err = (2*bm)**(degree+1)/factorial(degree+1)/(1-r)
    vals = []
    for a in range(2*n+1):
        z = F(1)
        for j in range(a):
            z *= F(3+2*j, 6+2*j)
        for j in range(2*n-a):
            z *= F(3+2*j, 6+2*a+2*j)
        total = z
        for j in range(degree):
            z *= F(3+2*(a+j), 6+2*(2*n+j))*2*bm/(j+1)
            total += z
        vals.append(total)
    M = np.array([[comb(n, i)*comb(n, j)*vals[i+j] for j in range(n+1)]
                  for i in range(n+1)], dtype=object)
    return M, err


def certificate(b, bm, n):
    b, bm = F(b), F(bm)
    C, e = electric(b, n)
    M, eta = moments(bm, n)
    g = np.array([F(1)]*(n+1), dtype=object)
    L = C@M
    for _ in range(140):
        y = L@g
        g = np.array([F(round(x*10**30/max(y)), 10**30) for x in y], dtype=object)
    assert min(g) > 0
    s = L@g/g
    xi = e/C.min()
    minor = (C.min()-e)/(C.max()+e)
    spread = max(s)/min(s)*(1+xi)*(1+eta)/(1-xi)-1
    loss = spread/minor
    assert 0 <= loss < 1
    ratio = (1+xi)*(1+eta)**2/((1-xi)*(1-loss)**2)
    mass = M@g
    J = C*np.outer(mass, mass)
    J = J/J.sum()
    mu = J.sum(axis=1)
    pair = J/np.outer(mu, mu)
    assert sum(mu) == 1 and min(mu) > 0 and (J == J.T).all()
    t = search(mu, pair)
    assert (t == t.transpose(2, 1, 0)).all()
    residual = max(abs(t@mu-pair).max(), abs(t.transpose(0, 2, 1)@mu-1).max())
    margin = t.min()-7*residual
    correction = (ratio-1)*(2*pair.max()+3)+ratio**2-1
    # All acceptance inequalities use exact arithmetic, including the LP residual.
    assert all(isinstance(x, F) for x in [ratio, margin, correction, residual])
    assert margin > correction
    print(f'beta={b} magnetic={bm} degree={n}  '
          f'electric abs error {float(e):.3g}  Perron loss {float(loss):.3g}')
    print(f'  pair range [{float(pair.min()):.6g},{float(pair.max()):.6g}]  '
          f'LP error {float(residual):.3g}  corrected margin {float(margin):.6g}'
          f'  continuum correction {float(correction):.3g}')
    return margin-correction


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for exact verification.')
    for args in [(8, 8, 12), (10, F(2, 5), 14)]:
        certificate(*args)
