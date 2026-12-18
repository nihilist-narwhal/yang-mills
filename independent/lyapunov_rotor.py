"""Lyapunov + local Poincare (Bakry-Barthe-Cattiaux-Guillin) bound for the
Poincare constant of a ground-state measure psi^2, on rotors.

H = -(1/2) d^2 + V on the circle (k = 1). By the Doob transform the gap is
E1 - E0 = kappa(psi^2)/2, where kappa is the Poincare constant of psi^2 for
the Dirichlet form int |f'|^2 psi^2. The Doob generator is
L f = f'' + 2 (psi'/psi) f'.

Lyapunov function U = M/psi with M = max psi (so U >= 1). The Schrodinger
equation psi'' = 2 (V - E0) psi gives exactly
    -L U / U = 2 (V - E0),
so the drift condition only involves the known potential and E0.
Take C = {2 (V - E0) < theta}. Then L U <= -theta U off C and
L U <= -theta U + b on C with b = sup_C U (theta - 2 (V - E0)).
BBCG: kappa >= theta * kappa_C / (kappa_C + b), with kappa_C the Neumann
Poincare constant of psi^2 restricted to C (zero if C is disconnected).

We compare: exact kappa, best Lyapunov bound over theta, and pointwise
Bakry-Emery inf(-(log psi^2)'') (Ric = 0 on the circle).

Run: python3 -B independent/lyapunov_rotor.py
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh_tridiagonal


def ground(Vf, n=1500):
    h = 2 * np.pi / n
    x = h * np.arange(n)
    V = Vf(x)
    main = 1 / h ** 2 + V
    off = -0.5 / h ** 2 * np.ones(n - 1)
    H = sp.diags([main, off, off], [0, 1, -1]).tolil()
    H[0, n - 1] = H[n - 1, 0] = -0.5 / h ** 2
    w, v = eigsh(H.tocsc(), k=2, sigma=V.min() - 1)
    o = np.argsort(w)
    w, v = w[o], v[:, o]
    psi = np.abs(v[:, 0]); psi /= np.sqrt((psi ** 2).sum() * h)
    return x, h, V, psi, w[0], w[1]


def neumann_poincare(weights, h):
    """Poincare constant of a 1D interval measure with given grid weights
    (Neumann ends) for the Dirichlet form sum w_mid (df/h)^2 h.
    Symmetrized tridiagonal generalized eigenproblem."""
    m = len(weights)
    if m < 3:
        return np.inf
    wm = 0.5 * (weights[:-1] + weights[1:]) / h
    diag = np.zeros(m); diag[:-1] += wm; diag[1:] += wm
    off = -wm
    s = 1 / np.sqrt(weights * h)
    d = diag * s * s
    e = off * s[:-1] * s[1:]
    vals = eigh_tridiagonal(d, e, select="i", select_range=(0, 1), eigvals_only=True)
    return vals[1]


def lyapunov_bound(x, h, V, psi, E0, thetas):
    U = psi.max() / psi
    drift = 2 * (V - E0)  # = -LU/U
    best = (0.0, None)
    for th in thetas:
        inC = drift < th
        if inC.all():
            kC = None  # C is the whole circle: no gain
            continue
        # connected components of C on the circle
        idx = np.where(inC)[0]
        # rotate so that a point outside C sits at index 0
        start = np.where(~inC)[0][0]
        order = np.roll(np.arange(len(x)), -start)
        comps, cur = [], []
        for i in order:
            if inC[i]:
                cur.append(i)
            elif cur:
                comps.append(cur); cur = []
        if cur:
            comps.append(cur)
        if len(comps) != 1:
            continue  # disconnected C: local Poincare constant is zero
        c = comps[0]
        kC = neumann_poincare(psi[c] ** 2, h)
        b = np.max(U[c] * (th - drift[c]))
        val = th * kC / (kC + b)
        if val > best[0]:
            best = (val, th)
    return best


def be_pointwise(x, h, psi):
    lp = np.log(psi ** 2)
    d2 = (np.roll(lp, -1) - 2 * lp + np.roll(lp, 1)) / h ** 2
    return d2.max() * -1 if False else (-d2).min()


CASES = [
    ("single well  g(1-cos x)", lambda g: (lambda x: g * (1 - np.cos(x)))),
    ("two shallow wells g(1-cos x)+.35g cos3x", lambda g: (lambda x: g * (1 - np.cos(x)) + 0.35 * g * np.cos(3 * x))),
    ("double well  g cos 2x", lambda g: (lambda x: g * np.cos(2 * x))),
]

if __name__ == "__main__":
    print("case                                   g     exact kappa   Lyapunov bound   ratio    pointwise BE")
    for name, fam in CASES:
        for g in (2.0, 8.0, 32.0):
            x, h, V, psi, E0, E1 = ground(fam(g))
            kappa = 2 * (E1 - E0)
            dr = 2 * (V - E0)
            thetas = np.linspace(max(dr.min(), 1e-6), dr.max() * 1.05, 120)
            lb, th = lyapunov_bound(x, h, V, psi, E0, thetas)
            be = be_pointwise(x, h, psi)
            print(f"{name:<38} {g:<5} {kappa:.4e}    {lb:.4e}       {lb / kappa:.3f}    {be:+.3e}")
            assert lb <= kappa * (1 + 1e-6)
