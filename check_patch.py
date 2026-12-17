"""Numerical and combinatorial controls for patch.md and window.md."""
from itertools import combinations, product
from math import exp, expm1, pi

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import roots_legendre


def curl(n):
    """Free four-dimensional cell complex, one real color."""
    axes = range(4)
    points = list(product(range(n), repeat=4))
    edges = {(x, i): j for j, (x, i) in enumerate(
        (x, i) for x in points for i in axes if x[i]+1 < n)}

    def inc(x, i):
        return x[:i] + (x[i]+1,) + x[i+1:]

    rows, patches = [], {}
    for x in points:
        for i, j in combinations(axes, 2):
            if x[i]+1 >= n or x[j]+1 >= n:
                continue
            row = np.zeros(len(edges))
            row[[edges[x, i], edges[inc(x, i), j]]] = 1
            row[[edges[x, j], edges[inc(x, j), i]]] = -1
            if x[i] % 2 == x[j] % 2 == 0:
                patches.setdefault(tuple(y//2 for y in x), []).append(len(rows))
            rows.append(row)
    return np.array(rows), list(patches.values())


def frame_test():
    d, patches = curl(4)
    u, s, _ = np.linalg.svd(d, full_matrices=False)
    u = u[:, s > 1e-9]
    assert u.shape[1] == d.shape[1] - 4**4 + 1
    whitened = []
    low = 1.
    for ix in patches:
        assert len(ix) == 24
        r = u[ix]
        vals, vec = np.linalg.eigh(r @ r.T)
        nz = vals > 1e-9
        assert nz.sum() == 17  # 32 edges minus 15 tree links
        low = min(low, vals[nz].min())
        w = vec[:, nz].T @ r / np.sqrt(vals[nz, None])
        assert np.linalg.norm(w @ w.T - np.eye(17)) < 1e-11
        whitened.append(w)
    gram = np.vstack(whitened) @ np.vstack(whitened).T
    norm = np.linalg.eigvalsh(gram)[-1]
    assert 1.01 < norm <= 1/low + 1e-10  # patches are correlated
    print("4D patches, min positive covariance, entropy factor, bound:",
          len(patches), low, norm, 1/low)


def pin_paths():
    # Every connected surviving set with <=3 edges is a simple path
    # with endpoints at pins: no cycles or three-arm stars are possible.
    # No unpinned vertex is adjacent to two pin vertices.
    origin = (0,)*4
    ends = [((origin,), 0)]
    counts = [0]*4
    while ends:
        path, depth = ends.pop()
        if depth == 3:
            continue
        x = path[-1]
        for i, direction in product(range(4), (-1, 1)):
            y = x[:i] + (x[i]+direction,) + x[i+1:]
            if y in path or (x[0] == y[0] == 0):
                continue
            if y[0] == 0:
                counts[depth+1] += 1
            else:
                ends.append((path+(y,), depth+1))
    assert counts == [0, 0, 0, 12]
    print("rooted returns at lengths 1,2,3:", counts[1:])


def gaussian(m, omega):
    a = 1/m
    r, d = exp(-a*omega), -expm1(-2*a*omega)
    w = r**np.arange(1, m+1)/((1+r)*m)
    c = np.convolve(w, [1., 1.])
    loss = -expm1(-2*omega)
    noisy = (d/r)*(w @ w)
    assert abs(noisy*m**2/loss - r/(1+r)**2) < 1e-11
    # Posterior precision = AR(1) precision + pair-sum precision.
    ab = np.zeros((3, m+1))
    ab[1, :] = (1+r*r)/d
    ab[1, [0, -1]] = 1/d
    ab[0, 1:] = ab[2, :-1] = -r/d
    ab[1] += np.convolve(np.ones(m), [1., 1.])*r/d
    ab[0, 1:] += r/d
    ab[2, :-1] += r/d
    optimal = c @ solve_banded((1, 1), ab, c)
    assert 0 < optimal <= noisy*(1+1e-10)
    return noisy*m*m, optimal*m*m


def field(h):
    # Radial and transverse coordinate Rayleigh quotients, S^3.
    x, weights = roots_legendre(300)
    angle = (x+1)*pi/2
    p = weights*np.sin(angle)**2*np.exp(h*(np.cos(angle)-1))
    p /= p.sum()
    z = np.cos(angle)
    radial = p @ ((z - p@z)**2)
    transverse = (p @ np.sin(angle)**2)/3
    return h*radial/(1-p@(z*z)), h*transverse/(1-transverse)


if __name__ == "__main__":
    frame_test()
    pin_paths()
    for omega in (1., .1, .01, .001):
        for m in (32, 256, 2048):
            est, opt = gaussian(m, omega)
            print(f"omega {omega:g} m {m:4} scaled errors {est:.9g} {opt:.9g}")
    for h in (10, 100, 1000):
        radial, transverse = field(h)
        print(f"field {h} scaled variance/energy {radial:.6f} {transverse:.6f}")
    assert abs(radial-.5) < .002 and abs(transverse-1) < .002
