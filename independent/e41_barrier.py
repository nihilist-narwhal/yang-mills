"""E41's symmetric pair criterion with a time-even barrier.

Model: rotor (unit circle, ell = 1) with Wilson kinetic kernel and a
magnetic potential, transfer
    T(x, y) = exp(-V(x)/2) exp(beta cos(x - y)) exp(-V(y)/2),
    V(x) = gamma cos(2x)        (two wells, barrier height 2 gamma).
E41 (1): the transfer gap m obeys m >= log(1 + lambda_+ / beta), i.e.
    lambda_+ <= beta (e^m - 1),
where lambda_+ is the Poincare constant of the stationary pair law
    p(x, y) ∝ psi(x) T(x, y) psi(y)
on functions symmetric under x <-> y, with energy |d_x H|^2 + |d_y H|^2.

We compute m from the transfer spectrum and lambda_+ from a sparse
generalized eigenproblem on a periodic grid, and report the ratio
    rho = lambda_+ / (beta (e^m - 1))  in (0, 1].
rho near 1 means the criterion is sharp; rho -> 0 means it is lossy.

Run: python3 -B independent/e41_barrier.py
"""
import sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


def transfer_spectrum(beta, gamma, n):
    x = 2 * np.pi * np.arange(n) / n
    h = 2 * np.pi / n
    V = gamma * np.cos(2 * x)
    K = np.exp(beta * (np.cos(x[:, None] - x[None, :]) - 1))
    T = np.exp(-V / 2)[:, None] * K * np.exp(-V / 2)[None, :] * h
    w, v = np.linalg.eigh(T)
    psi = np.abs(v[:, -1])
    return x, psi, w[-1], w[-2], T


def pair_lambda(beta, gamma, n):
    x, psi, l0, l1, T = transfer_spectrum(beta, gamma, n)
    m = np.log(l0 / l1)
    p = psi[:, None] * T * psi[None, :]
    p /= p.sum()
    N = n * n
    idx = np.arange(N).reshape(n, n)
    h = 2 * np.pi / n
    rows, cols, vals = [], [], []
    # forward differences in x (axis 0) and y (axis 1), periodic, edge weight = mean
    diag = np.zeros(N)
    for axis in (0, 1):
        nb = np.roll(idx, -1, axis=axis)
        pe = (p + np.roll(p, -1, axis=axis)) / 2 / h ** 2
        a, b, wgt = idx.ravel(), nb.ravel(), pe.ravel()
        np.add.at(diag, a, wgt); np.add.at(diag, b, wgt)
        rows += [a, b]; cols += [b, a]; vals += [-wgt, -wgt]
    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() + sp.diags(diag)
    # restrict to symmetric functions: H(i,j) = H(j,i)
    iu = np.array([(i, j) for i in range(n) for j in range(i, n)])
    S = sp.coo_matrix((np.ones(2 * len(iu)),
                       (np.concatenate([idx[iu[:, 0], iu[:, 1]], idx[iu[:, 1], iu[:, 0]]]),
                        np.concatenate([np.arange(len(iu))] * 2))), shape=(N, len(iu))).tocsr()
    S.data[:] = 1.0
    S = S.multiply(1.0)  # duplicate diagonal entries were summed to 2: rescale below
    S = sp.csr_matrix((np.where(S.data > 1, 1.0, S.data), S.indices, S.indptr), shape=S.shape)
    As = (S.T @ A @ S).tocsc()
    Bs = (S.T @ sp.diags(p.ravel()) @ S).tocsc()
    vals = eigsh(As, k=3, M=Bs, sigma=-1e-6, which="LM", return_eigenvectors=False)
    vals = np.sort(vals)
    lam = vals[1]  # vals[0] ~ 0 is the constant
    return m, lam, vals[0]


def pair_lambda_aniso(eps, gamma, k, n):
    """Anisotropic transfer exp(-eps V/2) exp((k/eps)(cos(x-y)-1)) exp(-eps V/2):
    approaches exp(-eps H), H = -(1/(2k)) d^2 + V, as eps -> 0. Kinetic beta_t = k/eps.
    Returns (m per step, lambda_+, beta_t (e^m - 1))."""
    x = 2 * np.pi * np.arange(n) / n
    h = 2 * np.pi / n
    V = eps * gamma * np.cos(2 * x)
    bt = k / eps
    K = np.exp(bt * (np.cos(x[:, None] - x[None, :]) - 1))
    T = np.exp(-V / 2)[:, None] * K * np.exp(-V / 2)[None, :] * h
    w, v = np.linalg.eigh(T)
    psi = np.abs(v[:, -1])
    m = np.log(w[-1] / w[-2])
    p = psi[:, None] * T * psi[None, :]
    p /= p.sum()
    lam = _lambda_from_pair(p, n)
    return m, lam, bt * (np.exp(m) - 1)


def _lambda_from_pair(p, n):
    N = n * n
    idx = np.arange(N).reshape(n, n)
    h = 2 * np.pi / n
    rows, cols, vals = [], [], []
    diag = np.zeros(N)
    for axis in (0, 1):
        nb = np.roll(idx, -1, axis=axis)
        pe = (p + np.roll(p, -1, axis=axis)) / 2 / h ** 2
        a, b, wgt = idx.ravel(), nb.ravel(), pe.ravel()
        np.add.at(diag, a, wgt); np.add.at(diag, b, wgt)
        rows += [a, b]; cols += [b, a]; vals += [-wgt, -wgt]
    A = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(N, N)).tocsr() + sp.diags(diag)
    iu_i, iu_j = np.triu_indices(n)
    cols_s = np.arange(len(iu_i))
    S = sp.coo_matrix((np.ones(len(iu_i)), (idx[iu_i, iu_j], cols_s)), shape=(N, len(iu_i)))
    off = iu_i != iu_j
    S2 = sp.coo_matrix((np.ones(off.sum()), (idx[iu_j[off], iu_i[off]], cols_s[off])),
                       shape=(N, len(iu_i)))
    S = (S + S2).tocsr()
    As = (S.T @ A @ S).tocsc()
    Bs = (S.T @ sp.diags(p.ravel()) @ S).tocsc()
    vals = np.sort(eigsh(As, k=3, M=Bs, sigma=-1e-6, which="LM", return_eigenvectors=False))
    return vals[1]


def hamiltonian_limit_table():
    print("\nHamiltonian limit: H = -(1/2) d^2 + gamma cos 2x, time step eps (k = 1)")
    print("gamma  eps     n    E = m/eps    lambda_+     beta_t(e^m-1)   ratio")
    for gamma in (2.0, 8.0):
        for eps, n in ((0.5, 160), (0.2, 200), (0.1, 260), (0.05, 360)):
            m, lam, b = pair_lambda_aniso(eps, gamma, 1.0, n)
            print(f"{gamma:<5}  {eps:<6} {n:<4} {m / eps:.5e}  {lam:.5e}  {b:.5e}     {lam / b:.4f}")
            assert lam <= b * 1.02


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 160
    print(f"grid n = {n}")
    print("beta  gamma   barrier  m          lambda_+    beta(e^m-1)   rho = ratio   (const eig)")
    out = []
    for beta in (2.0, 4.0, 8.0):
        for gamma in (0.0, 1.0, 2.0, 4.0, 6.0, 8.0):
            m, lam, z = pair_lambda(beta, gamma, n)
            bound = beta * (np.exp(m) - 1)
            out.append((beta, gamma, m, lam, bound))
            print(f"{beta:<5} {gamma:<6}  {2 * gamma:<7}  {m:.4e}  {lam:.4e}  {bound:.4e}    "
                  f"{lam / bound:.4f}        {z:.1e}")
            assert lam <= bound * 1.02, "E41 (1) violated beyond grid error"
    print("\nBarrier scaled with beta, gamma = g beta (rates -log(.)/beta)")
    for g in (0.25, 0.5):
        for beta in (4.0, 8.0, 12.0):
            nn = max(160, int(60 * np.sqrt(beta)))
            m, lam, _ = pair_lambda(beta, g * beta, nn)
            b = beta * (np.exp(m) - 1)
            print(f"  g={g} beta={beta:<5} m={m:.3e} lambda+={lam:.3e} ratio={lam / b:.3e}"
                  f"  rate(m)={-np.log(m) / beta:.3f} rate(lambda)={-np.log(lam) / beta:.3f}")
    hamiltonian_limit_table()
