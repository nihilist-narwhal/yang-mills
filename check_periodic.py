"""Numerical cross-checks for E25–E28, Python 3 + NumPy.
No Monte Carlo data or limit extrapolation is used to prove the bounds.
"""
import itertools as it
from math import log, pi, prod, sqrt
import numpy as np
from numpy.testing import assert_allclose as check


def grid(shape):
    return list(it.product(*map(range, shape)))


def frequencies(shape):
    return 4 * np.sum(np.sin(pi * np.array(grid(shape)) / shape) ** 2, axis=1)


def curls(shape):
    """Unweighted scalar cochains, tree points toward smaller coordinates."""
    n = prod(shape)
    directions = range(4)
    points = grid(shape)
    edges = list(it.product(points, directions))
    pairs = list(it.combinations(directions, 2))
    rows = list(it.product(points, pairs))
    a = np.zeros((len(rows), len(edges)))
    f = np.zeros((len(rows), 6))
    index = {edge: j for j, edge in enumerate(edges)}
    step = lambda x, i, d: tuple((v + d * (i == j)) % shape[j] for j, v in enumerate(x))
    for b, (x, (i, j)) in enumerate(rows):
        for y, k, sign in ((x, i, 1), (step(x, i, 1), j, 1),
                           (step(x, j, 1), i, -1), (x, j, -1)):
            a[b, index[y, k]] += sign
        if x[i] == shape[i] - 1 and x[j] == shape[j] - 1:
            f[b, pairs.index((i, j))] = 1
    removed = set()
    for x in points[1:]:
        i = max(j for j in directions if x[j])
        removed.add(index[step(x, i, -1), i])
    for i in directions:
        removed.add(index[step(points[0], i, -1), i])
    a = np.delete(a, list(removed), axis=1)
    assert a.shape == (6*n, 3*n-3)
    gram = a.T @ a
    sign, logdet = np.linalg.slogdet(gram)
    assert sign == 1
    check(logdet, 2*np.log(frequencies(shape)[1:]).sum()-log(n), atol=2e-12)
    residual = f - a @ np.linalg.solve(gram, a.T @ f)
    check(residual.T @ residual,
          np.diag([n/(shape[i]*shape[j])**2 for i, j in pairs]), atol=2e-12)
    return logdet, residual


def partition(shape):
    """Compute the leading coefficient by angular quadrature and curl elimination."""
    n = prod(shape)
    logdet, residual = curls(shape)
    g = residual.T @ residual
    nodes, weights = np.polynomial.legendre.leggauss(44)
    w = np.einsum('i,j,k->ijk', weights, weights, weights).ravel()
    xyz = np.stack(np.meshgrid(nodes, nodes, nodes, indexing='ij'), -1).reshape(-1, 3)
    integral = 0.
    for p in range(4):
        t = np.insert(xyz, p, 1., axis=1)
        v = np.delete(np.eye(4), p, axis=1)
        wedge = np.stack([t[:, i, None]*v[j] - t[:, j, None]*v[i]
                          for i, j in it.combinations(range(4), 2)], axis=1)
        mats = 2 * (wedge.transpose(0, 2, 1) @ g @ wedge)
        integral += np.sum(w * pi**3 / np.linalg.det(mats))
    c0 = 16 * pi * integral / (2*pi**2)**4
    check(c0, 1/(8*pi*pi), rtol=2e-10)
    return log(c0) + (3*n-3)*log(sqrt(2/pi)) - 1.5*logdet


def traces(shape):
    s, *spatial = shape
    vol = prod(spatial)
    z = partition(shape)
    z2 = partition((2*s, *spatial))
    e = 2*np.arcsinh(np.sqrt(frequencies(spatial)[1:])/2)
    b = .5*log(pi) + 1.5*log(s**3/vol) + 6*np.log(np.tanh(s*e/2)).sum()
    check(z2 - 2*z, b, atol=1e-9)
    # Compare path integral with Laplace transform of predicted state count.
    norm = z - 3*s*vol*log(sqrt(2/pi)) + 3*s*e.sum() - log(8)
    laplace = (1.5*log(vol) - log(128*sqrt(2*pi)) - 4.5*log(s)
               - 6*np.log(-np.expm1(-s*e)).sum())
    check(norm, laplace, atol=1e-9)
    print(shape, 'rescaled purity', f'{np.exp(b):.9g}', 'sector trace', f'{np.exp(norm):.9g}')


def static(L):
    """Real-space curl with adjoint seam rotations vs momentum formula."""
    points = grid((L,)*3)
    angles = np.array([2.2, -.4, 1.1])
    d = np.zeros((9*L**3, 9*L**3))
    for b, (x, (i, j)) in enumerate(it.product(points, it.combinations(range(3), 2))):
        for k, m, sign in ((i, j, 1), (j, i, -1)):
            y = tuple((v + (a == k)) % L for a, v in enumerate(x))
            angle = angles[k] if y[k] == 0 else 0.
            c, s = np.cos(angle), np.sin(angle)
            r = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
            for z, mat in ((x, -np.eye(3)), (y, r)):
                start = 9*points.index(z) + 3*m
                d[3*b:3*b+3, start:start+3] += sign*mat
    p = 2*pi*np.array(points)/L
    energy = lambda q: 2*np.arcsinh(np.linalg.norm(np.sin(q/2), axis=1)).sum()
    h0 = 3*energy(p)
    loss = 2*(energy(p+angles/L)-energy(p))
    check(np.arcsinh(np.linalg.svd(d, compute_uv=False)/2).sum(), h0+loss, atol=1e-10)
    assert loss > 0
    print('L', L, 'scaled static loss', f'{L*loss:.9g}')


def kernel():
    rng = np.random.default_rng(565)
    # Dense random finite restrictions of the ambient kinetic kernel.
    for V in (1, 3, 8):
        for beta in (.01, .4, 50.):
            x = rng.normal(size=(75, 3*V, 4))
            x[:, :, 0] += sqrt(beta)
            x /= np.linalg.norm(x, axis=2, keepdims=True)
            u = beta*np.sum((x[:, None]-x[None, :])**2, axis=(2, 3))
            k = np.exp(-u/2)
            t = 1/(8*V)
            for diff in ((12*V-u)*k, ((1-2*t)**(-6*V)-np.exp(t*u))*k):
                assert np.linalg.eigvalsh(diff).min() > -1e-9
    print('Gaussian form comparisons passed')


def neutral():
    rng = np.random.default_rng(704)
    # E28 (3), including exact zero singular values.
    for rank in (0, 1, 4, 7):
        for eps in (1e-5, .01, .5):
            a = np.zeros((10, 7))
            a[:rank, :rank] = rng.normal(size=(rank, rank))
            u, s, v = np.linalg.svd(a, full_matrices=False)
            g = (u * np.where(s > 0, 1/np.sqrt(4+s*s), 0)) @ v
            delta = eps * rng.normal(size=a.shape)
            cost = lambda x: np.arcsinh(np.linalg.svd(x, compute_uv=False)/2).sum()
            assert cost(a+delta) >= cost(a) + (delta*g).sum() - (delta**2).sum()
    # Orbit averaging for a finite cyclic group with eight orbits.
    m = 17
    permutation = np.arange(8*m).reshape(8, m)
    k = rng.random((8*m, 8*m))
    k = k.T @ k
    f = rng.random(8*m)
    shifts = [np.roll(permutation, j, axis=1).ravel() for j in range(m)]
    k = np.mean([k[np.ix_(j, j)] for j in shifts], axis=0)
    g = np.sqrt(np.mean([f[j]**2 for j in shifts], axis=0))
    check(g @ g, f @ f, rtol=1e-13)
    check(g[shifts[1]], g, rtol=1e-13)
    assert g @ k @ g >= f @ k @ f
    print('Convex correction and orbit averaging passed')


if __name__ == '__main__':
    for shape in ((2, 2, 2, 2), (2, 2, 3, 4), (4, 3, 3, 3)):
        traces(shape)
    for side in (2, 3, 4):
        static(side)
    kernel()
    neutral()
