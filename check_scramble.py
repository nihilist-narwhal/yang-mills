"""Check second response moments using finite conditional projections."""
from itertools import product
from math import pi
import numpy as np


def test(beta):
    n = 10
    x = np.asarray(list(product((-1., 1.), repeat=n)))
    weight = np.exp(beta*(x*np.roll(x, 1, axis=1)).sum(axis=1))
    weight /= weight.sum()
    root = np.sqrt(weight)
    # Heat baths on one spin, in Euclidean coordinates.
    ids = np.arange(len(x))
    flip = ids[:, None] ^ (1 << np.arange(n)[::-1])
    den = weight[:, None]+weight[flip]
    a, b = weight[flip]/den, root[:, None]*root[flip]/den

    def D(u):
        return a*u[:, None]-b*u[flip]

    # A quadratic and a linear function of the total spin.
    spin = x.sum(axis=1)
    f = root*(spin+.35*(spin**2-weight@spin**2))
    f /= np.linalg.norm(f)
    H = D(f)
    K = H.T@H
    dist = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    dist = np.minimum(dist, n-dist)
    far = dist > 1
    mixed = np.array([np.sum(D(h)**2, axis=0) for h in H.T])
    np.testing.assert_allclose(mixed[far], K[far], atol=1.e-12)
    # Discrete cycle version. For a unit vector of weights, translate it
    # around the ring and identify the omitted double commutator term.
    w = np.sin(pi*np.arange(1, 6)/6)
    w /= np.linalg.norm(w)
    w = np.pad(w, (0, n-5))
    W = np.array([np.roll(w, i) for i in range(n)])
    deficit = 1-W.T@W
    far_cost = np.sum((deficit*mixed)[far])
    retained = np.linalg.norm(H@W.T)**2
    rhs = np.linalg.norm(H.sum(axis=1))**2-np.sum((deficit*K)[~far])
    np.testing.assert_allclose(far_cost+retained, rhs, atol=1.e-12)
    assert 0 < far_cost <= rhs
    # Tensorization over a separated mask while the other spins stay fixed.
    mask = [2, 4, 6, 8]
    u = H[:, 0]
    v = u.copy()
    for j in mask:
        v -= D(v)[:, j]
    assert np.linalg.norm(u-v)**2 <= mixed[0, mask].sum()+1.e-11
    print(f'beta {beta:.2f}  mixed {far_cost:.8f} + localized {retained:.8f} = {rhs:.8f}')


if __name__ == '__main__':
    for coupling in (.2, .6, 1.2):
        test(coupling)
