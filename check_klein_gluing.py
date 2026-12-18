"""Test E47 gluings on finite matrices. The spins are tetrahedral, not continuous."""
from itertools import product
import numpy as np


def transfer(m, a, b, beta):
    # Four sign triples of product +1. Half-turns act by XOR on labels.
    spins = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])/np.sqrt(3)
    labels = np.array(list(product(range(4), repeat=m)))
    rows = spins[labels]
    energy = (rows[:, 1:]*rows[:, :-1]).sum(axis=(1, 2))
    energy += (rows[:, -1]*spins[labels[:, 0] ^ a]).sum(axis=1)
    perm = (labels ^ b) @ (4**np.arange(m)[::-1])
    v = rows.reshape(len(rows), -1)
    matrix = np.exp(beta*(v@v.T + .5*(energy[:, None]+energy)))/4**m
    return matrix, perm


def check(beta):
    def close(x, y):
        np.testing.assert_allclose(x, y, atol=2e-12, rtol=2e-10)

    def affinity(m, a):
        k, b = transfer(m, a, 2, beta)
        z = np.trace(k@k)
        j = k*k/z
        w = np.sqrt(j)
        c = np.einsum('xy,zw,zy,xw->', w, w, w, w[b])
        close(c*z*z, np.trace(np.linalg.matrix_power(k, 4)[b]))
        return c, z

    def glue(m):
        c, z = affinity(m, 1)
        d, y = affinity(m, 0)
        return c/d*(z/y)**2, d, y

    u, d2, y2 = glue(2)
    x, d1, y1 = glue(1)
    t, g = transfer(4, 2, 1, beta)
    even, odd, r = [], [], []
    for n in (1, 2, 4):
        power = np.linalg.matrix_power(t, n)
        z, zg = np.trace(power), np.trace(power[g])
        even.append((z+zg)/2)
        odd.append((z-zg)/2)
        r.append(zg/z)
    close([x, u], r[:2])
    for sign, sector in [(1, even), (-1, odd)]:
        close(sector[1]/sector[0]**2,
              2*(1+sign*u)/(1+sign*x)**2 * d2/d1**2 * (y2/y1**2)**2)
    def q(v):
        return (1-v)/(1+v)
    p, m = [z[2]/z[1]**2 for z in (even, odd)]
    close(q(r[2]), q(u)**2*m/p)
    close(1-r[2], (1-u)**2*m/(2*((even[2]+odd[2])/(even[1]+odd[1])**2)))
    assert q(u)**2*odd[1]/odd[0]**2 <= q(r[2]) <= q(u)**2*even[0]**2/even[1]


if __name__ == '__main__':
    for beta in (.3, .8, 1.5, 2.):
        check(beta)
        print('Gluing identities and bounds passed at beta', beta)
