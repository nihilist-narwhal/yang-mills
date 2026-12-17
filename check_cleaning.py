"""SU(2) frame covariance, exact binary torus analogue and a small code test."""
from itertools import combinations, product
import numpy as np
from check_twist import prod, inv, shift, plaq


def random_links(rng, shape):
    v = rng.normal(size=shape+(4,))
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def frame(U, i):
    j, k = (i+1) % 3, (i+2) % 3
    p = plaq(U[j], U[k], j, k)[..., 1:]
    # Based at x, walk -j, +k, +j, -k.
    a = inv(np.roll(U[j], 1, axis=j))
    q = prod(prod(a, np.roll(U[k], 1, axis=j)), inv(prod(U[k], shift(a, k))))[..., 1:]
    e = p/np.linalg.norm(p, axis=-1, keepdims=True)
    q -= e*np.sum(e*q, axis=-1, keepdims=True)
    f = q/np.linalg.norm(q, axis=-1, keepdims=True)
    return np.stack([e, f, np.cross(e, f)], axis=-1)


def update(U, i, h):
    out = U.copy()
    F = frame(U, i)
    a = h.copy()
    a[..., 1:] = np.einsum('...ij,...j->...i', F, h[..., 1:])
    out[i] = prod(a, U[i])
    return out


def test_frames():
    rng = np.random.default_rng(755)
    shape = (5,)*3
    U = random_links(rng, (3,)+shape)
    g = random_links(rng, shape)
    def gauge(x):
        return np.array([prod(prod(g, x[i]), inv(shift(g, i))) for i in range(3)])
    def twist(x):
        y = x.copy()
        for i in range(3):
            y[i][np.indices(shape)[i] == 0] *= -1
        return y
    for i in range(3):
        h = random_links(rng, shape)
        V = update(U, i, h)
        assert np.max(abs(frame(U, i)-frame(V, i))) < 1e-12
        for a, b in [(gauge(V), update(gauge(U), i, h)),
                     (twist(V), update(twist(U), i, h)), (update(V, i, inv(h)), U)]:
            assert np.max(abs(a-b)) < 1e-12
    print('all 375 link frames: gauge, twist and inverse checks passed')


def binary_torus(n):
    # X^a Z^b survives local Z_plaquette phases and link X errors iff
    # b=0 and da=0. Divide flat a by vertex gauges.
    sites = list(product(range(n), repeat=3))
    edges = {(x, i): j for j, (x, i) in enumerate(product(sites, range(3)))}
    def step(x, i, s=1):
        return tuple((v+s*(j == i)) % n for j, v in enumerate(x))
    def mask(es):
        return sum(1 << edges[e] for e in es)
    faces = [mask([(x, i), (step(x, i), j), (step(x, j), i), (x, j)])
             for x in sites for i, j in combinations(range(3), 2)]
    gauges = [mask([(x, i) for i in range(3)] +
                   [(step(x, i, -1), i) for i in range(3)]) for x in sites]
    seams = [mask([(x, i) for x in sites if x[i] == 0]) for i in range(3)]
    def rank(rows):
        basis = {}
        for x in rows:
            while x:
                pivot = x.bit_length()
                if pivot not in basis:
                    basis[pivot] = x
                    break
                x ^= basis[pivot]
        return len(basis)
    assert all((p & x).bit_count() % 2 == 0 for p in faces for x in gauges+seams)
    assert len(edges)-rank(faces) == rank(gauges+seams) == rank(gauges)+3
    print('binary side', n, 'edge/face rank/gauge rank', len(edges), rank(faces), rank(gauges))


def erasure_code():
    # |0> = (0000+1111)/sqrt2, |1> = (0011+1100)/sqrt2.
    # Use unnormalized integer columns so all tests are exact.
    V = np.zeros((16, 2), dtype=int)
    V[[0, 15], 0] = 1
    V[[3, 12], 1] = 1
    I = np.eye(2, dtype=int)
    X, Z = I[::-1], np.diag([1, -1])
    ops = []
    for i in range(4):
        def at(A):
            return np.kron(np.eye(2**i, dtype=int), np.kron(A, np.eye(2**(3-i), dtype=int)))
        ops.append(at(X))
        for A in (X, Z, X@Z):
            assert not (V.T@at(A)@V).any()
    # A flip has representatives avoiding either pair. The two representatives
    # agree only on the code. Commutation with every one-site Pauli forces scalarity.
    L, R = ops[0]@ops[1], ops[2]@ops[3]
    assert np.array_equal(L@V, V@X) and np.array_equal(R@V, V@X)
    assert not np.array_equal(L, R)
    print('four exact one-site KL tests and distinct flip representatives passed')


if __name__ == '__main__':
    test_frames()
    for side in (2, 3, 5):
        binary_torus(side)
    erasure_code()
