"""Enumerate exterior controls and test the corner disintegration in corner.md."""
from itertools import product, combinations
import numpy as np
from scipy.special import ive
from check_cut import mul, inv


def step(x, i, sign=1):
    return tuple(a+sign*(k == i) for k, a in enumerate(x))


def geometry(n):
    vertices = list(product(range(n+1), repeat=4))
    edges = {(x, i) for x in vertices for i in range(4) if x[i] < n}
    internal, seen = [], set()
    fields = {e: [] for e in edges}
    for x in product(range(-1, n+1), repeat=4):
        for i, j in combinations(range(4), 2):
            p = [(x, i), (step(x, i), j), (step(x, j), i), (x, j)]
            free = [e for e in p if e in edges]
            if len(free) == 4:
                internal.append(p)
            elif free:
                assert len(free) == 1
                e = free[0]
                parallel, = [f for f in p if f != e and f[1] == e[1]]
                assert parallel not in seen
                seen.add(parallel)
                fields[e].append(parallel)
    rng = np.random.default_rng(431)
    def quat():
        q = rng.normal(size=4)
        return q/np.linalg.norm(q)
    U = {e: quat() for e in sorted(edges)}
    line = [(t, 0, 0, 0) for t in range(n+1)]
    spoke = {(x, i) for x in line for i in (1, 2, 3)}
    assert len(internal) == 6*n*n*(n+1)**2
    assert len(seen) == 24*n*(n+1)**2
    eq = np.eye(4)[0]
    F = {}
    for e, outer in fields.items():
        k = len(outer)
        assert k == sum(t in (0, n) for j, t in enumerate(e[0]) if j != e[1])
        if e in spoke:
            assert k in (2, 3)
            phase = 2*np.pi*np.arange(k)/k
            F[e] = np.array([np.cos(phase).sum(), np.sin(phase).sum(), 0., 0.])
            np.testing.assert_allclose(F[e], 0., atol=1.e-14)
        else:
            F[e] = k*eq

    def action(V, linear):
        a = 0.
        for e, f, g, h in internal:
            a += 1-np.dot(mul(V[e], V[f]), mul(V[h], V[g]))
        for e in V:
            a += np.dot(eq-V[e], linear[e])
        return a

    def gauge(V, frame):
        return {(x, i): mul(mul(frame.get(x, eq), u), inv(frame.get(step(x, i), eq)))
                for (x, i), u in V.items()}
    s = action(U, F)
    common = quat()
    np.testing.assert_allclose(action(gauge(U, dict.fromkeys(line, common)), F), s)
    R = {x: U[x, 1] for x in line}
    Z = gauge(U, {x: inv(r) for x, r in R.items()})
    for x in line:
        np.testing.assert_allclose(Z[x, 1], eq, atol=1.e-14)
    F0 = F.copy()
    line_cost = 0.
    for x in line[:-1]:
        assert F[x, 0][0] == 3
        F0[x, 0] = np.zeros(4)
        line_cost += 3*(1-U[x, 0][0])
        next_r = mul(mul(inv(U[x, 0]), R[x]), Z[x, 0])
        np.testing.assert_allclose(next_r, R[step(x, 0)], atol=1.e-14)
    np.testing.assert_allclose(action(Z, F0)+line_cost, s, atol=1.e-9, rtol=0)
    print(f'n={n} mixed={len(seen)} canceled spokes={len(spoke)} factorization passed')


def walk(beta, gap, m=1):
    d = np.arange(2, 501)
    lam = ive(d, 3*beta)/ive(1, 3*beta)
    assert np.all(np.diff(lam) <= 0)
    excess = d*d*lam**(2*m*gap)
    assert excess[250:].sum() < 1.e-26
    return lam[0]**gap, excess.sum()


if __name__ == '__main__':
    for side in (4, 6):
        geometry(side)
    print('beta  hidden steps   first harmonic    cycle excess m=1')
    for b, g in [(8, 2), (8, 32), (8, 128), (16, 256), (32, 512), (32, 2048)]:
        f, extra = walk(b, g)
        print(f'{b:4} {g:8}  {f:18.8g}  {extra:18.8g}')
