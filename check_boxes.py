"""Check the link geometry, localization constant and Gaussian calibration."""
from itertools import combinations
from math import cos, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad


def overlap(s):
    return (1-s)*cos(pi*s)+sin(pi*s)/pi if s < 1 else 0.


def plaquette_row():
    # Positive link in direction zero, all other links in its six plaquettes.
    I = np.eye(4)
    offsets = []
    for j in range(1, 4):
        for sign in (-1, 1):
            offsets += [sign*I[j], .5*(sign*I[j]-I[0]), .5*(sign*I[j]+I[0])]
    assert len({tuple(x) for x in offsets}) == 18
    assert sum(x@x for x in offsets) == 12
    return offsets


def check_localization(R):
    # Compare exact integrals of translated weights with the Lipschitz bound.
    def w(x):
        return sqrt(2)*sin(pi*x) if 0 < x < 1 else 0.
    for s in (.5/R, 1/R):
        val = quad(lambda t: w(t)*w(t+s), 0., 1., points=[1-s])[0]
        assert abs(val-overlap(s)) < 1.e-12
    M = np.array([[np.prod([overlap(abs(x)/R) for x in (p-q)])
                   for q in points] for p in points])
    assert np.linalg.eigvalsh(M).min() > -1.e-12
    # Direct check of the localization identity on a coupled Gaussian law.
    # u = X^T B X / 2. E[L_i u L_j u] = B_ij^2 + S_ij E[g_i g_j].
    n = len(points)
    rng = np.random.default_rng(R)
    B = rng.normal(size=(n, n))
    B = (B+B.T)/2
    S = np.eye(n)
    for i, j in combinations(range(n), 2):
        if i == 0:
            S[i, i] += 1
            S[j, j] += 1
            S[i, j] = S[j, i] = -1.
    cov = np.linalg.inv(S)
    T = B@cov@B
    C = B**2 + S*T
    # Centered quadratic Gaussian scores give 2 tr(A_i cov A_j cov).
    A = np.einsum('ik,ij->ikj', S, B)
    A = (A+A.transpose(0, 2, 1))/2@cov
    direct = 2*np.einsum('ijk,lkj->il', A, A)
    np.testing.assert_allclose(C, direct, atol=1.e-12)
    loc = np.sum(M*direct)
    np.testing.assert_allclose(loc, C.sum()-np.sum((1-M)*C))
    cost = (1-M[0]).sum()*R**2
    assert cost < 6*pi**2
    assert loc <= C.sum()+cost*np.trace(T)/R**2
    return cost


def end_correlation(n, mB):
    # Widest transverse cross section, lowest Dirichlet sine mode.
    i, j = 7*n//16, 9*n//16+1   # one-based inclusive ends
    mass2 = (mB/n)**2 + 12*sin(pi/(2*(n+1)))**2
    k = np.arccosh(1+mass2/2)
    rho = np.sinh(k*i)/np.sinh(k*j)
    lap = (2+mass2)*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    C = np.linalg.inv(lap)
    A = np.linalg.cholesky(C[:i, :i])
    B = np.linalg.cholesky(C[j-1:, j-1:])
    white = np.linalg.solve(B, np.linalg.solve(A, C[:i, j-1:]).T)
    singular = np.linalg.svd(white, compute_uv=False)
    np.testing.assert_allclose(singular[0], rho, atol=1.e-11)
    assert singular[1] < 1.e-11
    return rho


def split_check():
    # Linear prediction on a nonstationary Gaussian ring.
    n, side = 41, 16
    rng = np.random.default_rng(404)
    mat = rng.normal(size=(n, n))
    S = mat.T@mat+np.eye(n)
    C = np.linalg.inv(S)
    u = rng.normal(size=n)

    def residual(z, length):
        ids = (z+np.arange(length)) % n
        return S[:, ids]@np.linalg.solve(S[np.ix_(ids, ids)], u[ids])

    H = np.array([residual(z, side) for z in range(n)])
    A = np.array([residual(z, 9) for z in range(n)])
    P, Q = H-A, H-np.roll(A, -7, axis=0)

    def inner(x, y):
        return np.sum((x@C)*y)/side

    energy = inner(P, P)+inner(Q, Q)
    r = 2*inner(P, Q)/energy
    child = inner(A, A)*side/9
    np.testing.assert_allclose(inner(H, P+Q), energy)
    np.testing.assert_allclose(2*inner(H, H)-energy, 2*(9/16)*child)
    assert (1-r)*inner(H, H) <= 2*(9/16)*child
    print('nonstationary split identity passed')


if __name__ == '__main__':
    split_check()
    points = [np.zeros(4)]+plaquette_row()
    mean = (2*sqrt(2)/pi)**4
    threshold = 6*pi**2/mean**2
    print(f'box threshold {threshold:.8f}')
    print('side   row cost   Gaussian mB=0   Gaussian mB=10')
    for side in (4, 8, 16, 32, 64, 128):
        lap = 2*np.eye(side)-np.eye(side, k=1)-np.eye(side, k=-1)
        gap = 4*side**2*np.linalg.eigvalsh(lap)[0]
        np.testing.assert_allclose(gap, 16*side**2*sin(pi/(2*(side+1)))**2)
        assert gap < threshold
        assert (gap+100 > threshold) == (side >= 64)
        print(f'{side:4}   {check_localization(side):8.4f}   {gap:14.6f}   {gap+100:14.6f}')
    for side in (32, 64, 128, 256):
        free, massive = [end_correlation(side, s) for s in (0, 16)]
        assert massive < 5/32 < free
        print(f'side {side:3}   end correlation mB=0 {free:.6f}   mB=16 {massive:.6f}')
