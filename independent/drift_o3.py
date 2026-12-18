"""Exact test of local block drift on the quantum O(3) rotor chain,
the Hamiltonian form of the 2D O(3) sigma model (gapped, asymptotically free).

H = (g^2/2) sum_i L_i^2 - (1/g^2) sum_i n_i . n_{i+1},  periodic, N sites.
Basis: complex spherical harmonics |l, m> per site, l <= lmax, total
M = sum m = 0 (the vacuum sector). Position operators from the standard
recursions, checked against quadrature.

Doob generator: L f = Delta f + 2 grad log psi . grad f (unit-sphere metric).
For the bond B = (0,1), S_B = 1 - n_0 . n_1, grad S_B = (-P_0 n_1, -P_1 n_0),
Delta S_B = 4 n_0 . n_1. For U_B = exp(c S_B):
   L U_B / U_B = c Delta S_B + c^2 |grad S_B|^2 + 2 c grad log psi . grad S_B.
We report D = grad log psi . grad S_B / |grad S_B|^2 (first-order drift),
maximize it over the other spins at fixed bond angle, and evaluate the full
drift F(c) = L U_B / (c U_B |grad S_B|^2) at small c.

Run: python3 -B independent/drift_o3.py
"""
import itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.special import sph_harm_y
from scipy.optimize import minimize


def site_ops(lmax):
    states = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    idx = {s: i for i, s in enumerate(states)}
    d = len(states)
    Z = np.zeros((d, d)); Pp = np.zeros((d, d))  # z and n_+ = x + i y
    for (l, m), i in idx.items():
        # z Y_lm = a(l,m) Y_{l+1,m} + a(l-1,m) Y_{l-1,m}
        a = lambda l, m: np.sqrt(((l + 1) ** 2 - m ** 2) / ((2 * l + 1) * (2 * l + 3)))
        if (l + 1, m) in idx:
            Z[idx[(l + 1, m)], i] += a(l, m)
        if (l - 1, m) in idx and l >= 1:
            Z[idx[(l - 1, m)], i] += a(l - 1, m)
        # (x + i y) Y_lm = -b1 Y_{l+1,m+1} + b2 Y_{l-1,m+1}
        b1 = np.sqrt((l + m + 1) * (l + m + 2) / ((2 * l + 1) * (2 * l + 3)))
        if (l + 1, m + 1) in idx:
            Pp[idx[(l + 1, m + 1)], i] += -b1
        if l >= 1 and (l - 1, m + 1) in idx:
            b2 = np.sqrt((l - m) * (l - m - 1) / ((2 * l - 1) * (2 * l + 1)))
            Pp[idx[(l - 1, m + 1)], i] += b2
    L2 = np.array([l * (l + 1) for l, m in states], dtype=float)
    ms = np.array([m for l, m in states])
    return states, Z, Pp, L2, ms


def check_ops(lmax=4):
    """Compare z and x+iy matrix elements with quadrature (sph_harm_y conventions)."""
    states, Z, Pp, _, _ = site_ops(lmax)
    th = np.linspace(0, np.pi, 160); ph = np.linspace(0, 2 * np.pi, 160, endpoint=False)
    T, P = np.meshgrid(th, ph, indexing="ij")
    w = np.sin(T) * (np.pi / 159) * (2 * np.pi / 160)
    Y = np.array([sph_harm_y(l, m, T, P) for l, m in states])
    z = np.cos(T); xp = np.sin(T) * np.exp(1j * P)
    Zq = np.einsum("aij,bij,ij->ab", Y.conj(), Y * z, w)
    Pq = np.einsum("aij,bij,ij->ab", Y.conj(), Y * xp, w)
    assert np.max(np.abs(Zq - Z)) < 2e-3, np.max(np.abs(Zq - Z))
    assert np.max(np.abs(Pq - Pp)) < 2e-3, np.max(np.abs(Pq - Pp))


def hamiltonian(N, lmax, g2):
    states, Z, Pp, L2, ms = site_ops(lmax)
    d = len(states)
    full = list(itertools.product(range(d), repeat=N))
    keep = [s for s in full if sum(ms[list(s)]) == 0]
    index = {s: i for i, s in enumerate(keep)}
    dim = len(keep)
    diag = np.array([0.5 * g2 * L2[list(s)].sum() for s in keep])
    Pm = Pp.T.conj()
    nzZ = [(j, i, Z[j, i]) for j in range(d) for i in range(d) if Z[j, i] != 0]
    nzP = [(j, i, Pp[j, i]) for j in range(d) for i in range(d) if Pp[j, i] != 0]
    nzM = [(j, i, Pm[j, i]) for j in range(d) for i in range(d) if Pm[j, i] != 0]
    from collections import defaultdict
    colZ = defaultdict(list); colP = defaultdict(list); colM = defaultdict(list)
    for j, i, v in nzZ: colZ[i].append((j, v))
    for j, i, v in nzP: colP[i].append((j, v))
    for j, i, v in nzM: colM[i].append((j, v))
    rows, cols, vals = [], [], []
    for a, s in enumerate(keep):
        for i in range(N):
            k = (i + 1) % N
            # n_i . n_k = z_i z_k + (P_i M_k + M_i P_k)/2
            for A, Bc, fac in ((colZ, colZ, 1.0), (colP, colM, 0.5), (colM, colP, 0.5)):
                for (ji, vi) in A[s[i]]:
                    for (jk, vk) in Bc[s[k]]:
                        t = list(s); t[i] = ji; t[k] = jk; t = tuple(t)
                        b = index.get(t)
                        if b is not None:
                            rows.append(b); cols.append(a); vals.append(-fac * vi * vk / g2)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(dim, dim)).tocsr() + sp.diags(diag)
    H = 0.5 * (H + H.conj().T)
    return states, keep, H


def ground(N, lmax, g2):
    states, keep, H = hamiltonian(N, lmax, g2)
    w, v = eigsh(H, k=2, which="SA")
    o = np.argsort(w)
    return states, keep, v[:, o[0]], w[o[1]] - w[o[0]]


def make_psi(states, keep, c, N):
    keep = np.array(keep)
    def psi(thetas, phis):
        Ys = [np.array([sph_harm_y(l, m, thetas[i], phis[i]) for l, m in states]) for i in range(N)]
        prod = np.ones(len(keep), dtype=complex)
        for i in range(N):
            prod *= Ys[i][keep[:, i]]
        return c @ prod
    return psi


def to_angles(n):
    n = n / np.linalg.norm(n)
    return np.arccos(np.clip(n[2], -1, 1)), np.arctan2(n[1], n[0])


def tangent_basis(n):
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = a - (a @ n) * n; e1 /= np.linalg.norm(e1)
    return e1, np.cross(n, e1)


def grad_log_psi(psi, ns, h=1e-5):
    """Gradient of log |psi| on (S^2)^N along tangent bases, by central differences
    on the geodesics exp_n(t e) = cos t n + sin t e."""
    N = len(ns)
    base = psi(*zip(*[to_angles(n) for n in ns]))
    phase = base / abs(base)
    def lp(nn):
        val = psi(*zip(*[to_angles(x) for x in nn]))
        return np.log(abs((val / phase).real))
    g = []
    for i in range(N):
        for e in tangent_basis(ns[i]):
            plus = [x.copy() for x in ns]; minus = [x.copy() for x in ns]
            plus[i] = np.cos(h) * ns[i] + np.sin(h) * e
            minus[i] = np.cos(h) * ns[i] - np.sin(h) * e
            g.append((lp(plus) - lp(minus)) / (2 * h))
    return np.array(g), base


def bond_drift(psi, ns, c=0.0):
    g, base = grad_log_psi(psi, ns)
    N = len(ns)
    gS = []
    nb = [ns[1], ns[0]] + [None] * (N - 2)
    for i in range(N):
        for e in tangent_basis(ns[i]):
            gS.append(-(e @ nb[i]) if i < 2 else 0.0)
    gS = np.array(gS)
    nrm = gS @ gS
    D = (g @ gS) / nrm
    lapS = 4 * ns[0] @ ns[1]
    F = (lapS + c * nrm) / nrm + 2 * D  # L U / (c U |grad S|^2) at this c
    return D, F, abs(base)


def config(phi0, free):
    """n0 = z-axis rotated by -phi0/2, n1 by +phi0/2 in the xz-plane; others free (theta, phi)."""
    n0 = np.array([np.sin(-phi0 / 2), 0, np.cos(-phi0 / 2)])
    n1 = np.array([np.sin(phi0 / 2), 0, np.cos(phi0 / 2)])
    rest = [np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
            for t, p in zip(free[0::2], free[1::2])]
    return [n0, n1] + rest


if __name__ == "__main__":
    check_ops()
    print("position-operator matrix elements agree with quadrature")
