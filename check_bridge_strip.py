"""Complete finite Z2 strip transfer, floating point, no interval claims."""
from math import log, tanh, sqrt
import numpy as np
from check_ward import cost


def strip(width, electric, magnetic):
    idx = np.arange(1 << width)
    perimeter = np.array([2*i.bit_count()+(i^(i<<1)).bit_count()
                          for i in range(1 << width)])
    pop = np.array([i.bit_count() for i in range(1 << width)])
    chars = 1-2*(pop[np.bitwise_and.outer(idx, idx)] % 2)
    bare = chars @ (tanh(electric)**perimeter)
    half = np.exp(-magnetic*pop)
    transfer = half[:, None]*bare[np.bitwise_xor.outer(idx, idx)]*half
    assert transfer.min() > 0
    vals, vecs = np.linalg.eigh(transfer)
    u = abs(vecs[:, -1])
    w = u*u
    p = transfer/vals[-1]*u[None, :]/u[:, None]
    np.testing.assert_allclose(p.sum(axis=1), 1., atol=1e-8)
    return p, w, vals/vals[-1]


def worst(p):
    best = 0.
    for i in range(len(p)):
        for j in range(i+1):
            joint = p[i, :, None]*p*p[None, :, j]
            norm = np.sqrt(joint.sum(axis=1)[:, None]*joint.sum(axis=0)[None, :])
            best = max(best, np.linalg.svd(joint/norm, compute_uv=False)[1])
    return best


def midpoint(p, w, f):
    q = p@p
    d = w@(f**2-(q@f)**2)
    mid = ((p*(p@f)[None, :])@p)/q
    j = mid-.5*(f[None, :]+f[:, None])
    var = lambda m: w@((q*m**2).sum(axis=1)-(q*m).sum(axis=1)**2)
    np.testing.assert_allclose(.25*d-var(mid), .5*(w@(f-q@f)**2)-var(j),
                               rtol=1e-7, atol=2e-13)


if __name__ == '__main__':
    print("beta width stride r defect worst_bridge sqrt(c2) guaranteed_mass true_mass")
    for beta in (log(3), 1.6):
        for n in range(1, 7):
            p, w, l = strip(n, beta, beta)
            for s in (1, 2):
                ps = np.linalg.matrix_power(p, s)
                r = l[-2]**s
                purity = (l**(2*s)).sum()/(l**s).sum()**2
                midpoint(ps, w, np.random.default_rng(n).normal(size=len(p)))
                rho = worst(ps)
                t = sqrt(cost(ps, w))
                assert r/(1+r*r) <= rho+1e-7
                assert r*r/(1+r*r) <= t+1e-7
                bound = max(0., .5*log((1-t)/t)/s)
                if n == 3 and beta == log(3) and s == 2:
                    np.testing.assert_allclose(1-purity, .05375437, atol=1e-8)
                print(f"{beta:.3f}", n, s,
                      *(f"{x:.6f}" for x in (r, 1-purity, rho, t, bound, -log(l[-2]))))

    for n in (1, 3, 6):
        p, w, l = strip(n, 3.5, .01)
        midpoint(p, w, np.random.default_rng(n).normal(size=len(p)))
        t = sqrt(cost(p, w))
        bound = .5*log((1-t)/t)
        assert 0 < bound < -log(l[-2])
        print('slow strip', n, 'sqrt(c2), lower, direct', t, bound, -log(l[-2]))
