"""Conditional replica rings, full swaps and targeted prediction swaps."""
from math import pi, exp, log
import numpy as np
from scipy.special import ive


def discrete():
    # Nonreversible ends with hidden labels. Coarsen to the scalar readings.
    rng = np.random.default_rng(71)
    joint = rng.lognormal(size=(6, 8))
    joint /= joint.sum()
    p = np.repeat([0., 1., 2.], 2)
    q = np.repeat([-1., 0., 1., 2.], 2)
    l, r = joint.sum(1), joint.sum(0)
    p -= l@p
    q -= r@q
    sig = np.linalg.svd(joint/np.sqrt(np.outer(l, r)), compute_uv=False)
    np.testing.assert_allclose(sig[0], 1.)
    step = (joint/l[:, None])@(joint.T/r[:, None])
    for m in (1, 2, 4):
        t = np.trace(np.linalg.matrix_power(step, m))-1
        np.testing.assert_allclose(t, np.sum(sig[1:]**(2*m)), atol=1.e-13)
    rho = 2*p@joint@q/(l@(p*p)+r@(q*q))
    assert abs(rho) <= sig[1]+1.e-13

    def swap(j, x, y):
        pair = j[:, :, None, None]*j[None, None, :, :]
        rev = pair.transpose(0, 3, 2, 1)
        D = np.maximum(pair-rev, 0)
        dx = (x[:, None]-x)[:, None, :, None]
        dy = (y[:, None]-y)[None, :, None, :]
        cost = np.sum(D*abs(dx*dy))/np.sum(pair*(dx*dx+dy*dy)/2)
        np.testing.assert_allclose(np.sum(D*dx*dy), np.sum(pair*dx*dy))
        return D.sum(), cost
    full = swap(joint, p, q)
    coarse = swap(joint.reshape(3, 2, 4, 2).sum(axis=(1, 3)), p[::2], q[::2])
    assert abs(rho) <= coarse[1]+1.e-13 <= full[1]+2.e-13
    assert coarse[0] <= full[0]
    print(f'discrete |r|={abs(rho):.6f} weighted costs full {full[1]:.6f} scalar {coarse[1]:.6f}')


def electric(order=96):
    # Stationary SU(2) electric square of controls.md in class coordinates.
    beta, gap = 24, 8
    t = pi*np.arange(1, order+1)/(order+1)
    w = 2*np.sin(t)**2/(order+1)
    n = np.arange(1, 50)
    chi = np.sin(t[:, None]*n)/np.sin(t[:, None])
    value = (ive(n, beta)/ive(1, beta))**(4*gap)
    k = (chi*value)@chi.T
    assert k.min() > 0
    np.testing.assert_allclose(k@w, 1., atol=1.e-12)
    A = np.sqrt(k*np.outer(w, w))
    affinity = np.sum((A@A.T)**2)
    copies = 1024
    bounds = [np.expm1(copies*np.log1p((value[1:]**(2*m)).sum()))**(1/(2*m))
              for m in (8, 16, 24)]
    # One useful coordinate. Markov step acts on it by the first eigenvalue.
    field = np.cos(t)
    np.testing.assert_allclose(k@(field*w), value[1]*field, atol=1.e-14)
    # On a TP2 table the weighted swap cost is exactly the linear correlation.
    assert np.min(np.diff(np.diff(np.log(k), axis=0), axis=1)) > 0
    assert bounds[-1] < 5/32 < bounds[0]
    return [value[1], affinity**copies, *bounds]


def gaussian(n, mass):
    t = np.arange(1, n+1)
    d = 4*np.sin(t*pi/(2*(n+1)))**2
    lam = np.add.outer(np.add.outer(d, d), d)
    k = 2*np.arcsinh(np.sqrt(lam+(mass/n)**2)/2)
    i = 7*n//16
    rho = np.sinh(i*k)/np.sinh((n+1-i)*k)
    rings = [np.expm1(-3*np.log1p(-rho**(2*m)).sum())**(1/(2*m))
             for m in (1, 2, 4, 8)]
    assert all(a > b for a, b in zip(rings, rings[1:]+[rho.max()]))
    return [rho.max(), *rings]


if __name__ == '__main__':
    discrete()
    e = electric()
    np.testing.assert_allclose(e, electric(64), rtol=1.e-9)
    print('electric rho, swap acceptance upper bound, rings 8,16,24')
    print(' '.join(f'{v:.8f}' for v in e))
    for mass in (0, 16, 20):
        vals = gaussian(128, mass)
        print(f'mB={mass:2}  rho, rings 1,2,4,8', ' '.join(f'{x:.6f}' for x in vals))
        assert (vals[3] < 5/32) == (mass > 0)
