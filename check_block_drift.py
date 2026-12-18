"""E44–E45. Exact lattice checks and a floating-point rotor comparison.

Rotor parameters follow independent/lyapunov_rotor.py at fa0cdf8.
"""
from collections import Counter
from itertools import combinations, product
from math import sqrt
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh


def flux(b, q):
    L = q*((b+2+q-1)//q)
    sites = list(product(range(L), repeat=3))
    axes = range(3)
    def step(x, i, d=1):
        return tuple((a+d*(i == j)) % L for j, a in enumerate(x))
    def angle(x, i):
        return sum(x[:i]) % q
    def edges(x, i, j):
        return [(x, i, 1), (step(x, i), j, 1), (step(x, j), i, -1), (x, j, -1)]
    faces = []
    boundary = Counter()
    for x in sites:
        for i in axes:
            assert (angle(x, i)+angle(step(tuple(-a % L for a in x), i, -1), i)) % q == 0
            for a in axes:
                # Translation, then the compensating vertex phase.
                phase = lambda z: sum(z[a+1:])
                assert (angle(step(x, a), i)+phase(x)-phase(step(x, i))-angle(x, i)) % q == 0
        for i, j in combinations(axes, 2):
            f = edges(x, i, j)
            assert sum(s*angle(y, a) for y, a, s in f) % q == 1
            faces.append(f)
            if max(x) <= b and x[i] < b and x[j] < b:
                for y, a, s in f:
                    boundary[y, a] += s
    assert sum(c*c for c in boundary.values()) == 12*b*(b+1)
    curl = [sum(s*boundary[y, a] for y, a, s in f) for f in faces]
    if b == 1:
        assert sum(c*c for c in curl) == 144
    internal = {(x, i) for x in sites for i in axes if max(x) <= b and x[i] < b}
    counts = Counter(sum((y, a) in internal for y, a, s in f) for f in faces)
    assert len(internal) == 3*b*(b+1)**2
    assert counts[4] == 3*b*b*(b+1) and counts[1] == 12*b*(b+1)
    assert counts[2] == counts[3] == 0


def rotor(v):
    n = len(v)
    h = 2*np.pi/n
    off = -.5/h**2
    matrix = diags([off, h**-2+v, off, off, off], [-1, 0, 1, 1-n, n-1],
                   shape=(n, n), format='csc')
    w, vec = eigsh(matrix, k=2, sigma=v.min()-1, v0=np.random.default_rng(4).normal(size=n))
    gap = 2*(w[1]-w[0])
    psi = abs(vec[:, 0])
    drift = 2*(v-w[0])
    best = np.zeros(2)
    for theta in np.linspace(1e-6, drift.max()*1.05, 120):
        mask = drift < theta
        starts = np.flatnonzero(mask & ~np.roll(mask, 1))
        if len(starts) != 1 or mask.sum() < 3:
            continue
        ix = (starts[0]+np.arange(mask.sum())) % n
        assert mask[ix].all()
        density = psi[ix]**2
        edge = (density[1:]+density[:-1])/(2*h*h)
        diagonal = (np.r_[0, edge]+np.r_[edge, 0])/density
        sub = -edge/np.sqrt(density[1:]*density[:-1])
        local = eigh_tridiagonal(diagonal, sub, select='i', select_range=(1, 1),
                                 eigvals_only=True)[0]
        old = ((theta-drift[ix])*psi.max()/psi[ix]).max()
        new = theta-drift.min()
        assert old >= new-1e-9
        best = np.maximum(best, theta*local/(local+np.array([old, new])))
    assert 0 <= best[0] <= best[1]+1e-9 <= gap+1e-8
    return best/gap


if __name__ == '__main__':
    for b in (1, 2, 3, 6):
        for q in (3, 4, 7):
            flux(b, q)
    print("Exact seams, symmetries, block counts and boundary forces passed")
    b = 16
    p, n = 3*b*b*(b+1), 3*b*(b+1)**2
    budget = 4/b+.15*sqrt(n/p)
    rate = 10*(.1*p)**1.5/sqrt(n)
    assert budget < .405 and rate > 3900
    print("Block budget per plaquette and exponential rate", budget, rate)
    x = 2*np.pi*np.arange(1500)/1500
    cases = (1-np.cos(x), 1-np.cos(x)+.35*np.cos(3*x), np.cos(2*x))
    data = [rotor(g*v) for v in cases for g in (2, 8, 32)]
    targets = [[.428,.628], [.423,.781], [.420,.880], [.474,.630],
               [.529,.813], [.589,.909], [0,0], [0,0], [0,0]]
    np.testing.assert_allclose(data, targets, atol=.00051)
    print("Note 10 and E45 grid fractions")
    print(np.round(data, 5))


def wilson_square(beta, n):
    """Physical one-square pair with R=5. Use a midpoint cutoff at pi/2."""
    from scipy.special import ive
    j = np.arange(1, n+1)
    x = np.pi*j/(n+1)
    action = 1-np.cos(x)
    kin_root = (ive(j, beta)/ive(1, beta))**2
    sine = sqrt(2/(n+1))*np.sin(np.outer(x, j))
    half = np.exp(-.5*beta*action)[:, None]*sine*kin_root
    eig, vec = np.linalg.eigh(half@half.T)
    band = vec[:, eig >= eig[-1]*np.exp(-5)]
    assert band.shape[1] == 2
    assert eig[-1] >= 3.**-6
    prob = np.linalg.norm(band[x >= np.pi/2], 2)**2
    bound = np.exp(5+6*np.log(3)-beta)
    assert 0 < prob < bound
    return prob, bound


if __name__ == '__main__':
    cost = 3-1.5*65/64*np.log(6)
    print("Wilson cube rate per plaquette at beta=16, b=64", cost)
    assert cost > .27
    for beta in (12, 16, 20, 24):
        q = wilson_square(beta, 512)
        print("Square beta, band tail, bound", beta, *q)
        np.testing.assert_allclose(q, wilson_square(beta, 768), rtol=.012)
