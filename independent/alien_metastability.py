"""Witten-Laplacian / Eyring-Kramers obstruction to Euclidean-Poincare routes
(E29 + E30 + E35), tested on the exactly solvable quantum rotor.

The rotor's Euclidean path integral with Wilson-type time action is the 1D
XY chain: measure  prod_i exp(beta cos(theta_{i+1} - theta_i)) on a long
periodic chain. Its transfer kernel exp(beta cos(theta - theta')) has
eigenvalues I_k(beta), so the physical gap is exactly
    m_true = log(I_0(beta) / I_1(beta)) ~ 1/(2 beta).

Euclidean Langevin (gradient) Poincare constant kappa of the chain, in the
long-chain limit: for a periodic g, the smoothed winding
    W = (1/2pi) sum_i g(phi_i),   phi_i = theta_{i+1} - theta_i,
has gradient d W / d theta_j = (g'(phi_{j-1}) - g'(phi_j)) / 2pi, and the
bond variables become i.i.d. von Mises(beta) as the chain grows. Hence
    kappa <= 2 Var(g') / Var(g)      for every periodic smooth g.
A winding-like g (g' = 1 except near phi = pi) makes the numerator a
phase-slip probability ~ e^{-2 beta}. Any bound of E30's form
m >= 2 arsinh sqrt(kappa / (c beta)) can therefore never exceed the value
obtained with kappa_test, which is exponentially smaller than m_true.

Run: python3 -B independent/alien_metastability.py
"""
import numpy as np
from scipy.linalg import eigh
from scipy.special import ive


def von_mises_grid(beta, n):
    phi = -np.pi + 2 * np.pi * (np.arange(n) + 0.5) / n
    logw = beta * (np.cos(phi) - 1)
    w = np.exp(logw)
    return phi, w / w.sum()


def kappa_eigen(beta, n=1200):
    """min over periodic grid functions g of 2 Var(Dg) / Var(g) (generalized
    eigenproblem; periodic forward difference D)."""
    phi, w = von_mises_grid(beta, n)
    h = 2 * np.pi / n
    D = (np.roll(np.eye(n), -1, axis=1) - np.eye(n)) / h
    wm = (w[:-1] + w[1:]) / 2  # weights at bond midpoints for g'
    wm = np.append(wm, (w[-1] + w[0]) / 2)
    Wd = np.diag(wm)
    num = 2 * (D.T @ Wd @ D - np.outer(D.T @ wm, D.T @ wm))
    den = np.diag(w) - np.outer(w, w)
    # remove constants: g = P y with P an orthonormal basis of {sum g = 0}
    Q, _ = np.linalg.qr(np.vstack([np.ones(n), np.eye(n)[:-1]]).T)
    P = Q[:, 1:]
    A, B = P.T @ num @ P, P.T @ den @ P
    B += 1e-300 * np.eye(len(B))
    vals = eigh(A, B, eigvals_only=True, subset_by_index=[0, 0])
    return vals[0]


def kappa_explicit(beta, n=20000):
    """Explicit test: g' = 1 - 2 pi rho, rho proportional to exp(-beta cos phi)
    (the Eyring-Kramers 'committor' choice). Exact quadrature on a fine grid."""
    phi, w = von_mises_grid(beta, n)
    h = 2 * np.pi / n
    rho = np.exp(-beta * (np.cos(phi) + 1)); rho /= rho.sum() * h
    gp = 1 - 2 * np.pi * rho
    g = np.cumsum(gp) * h
    g -= g.mean()
    var = lambda f: w @ f ** 2 - (w @ f) ** 2
    return 2 * var(gp) / var(g)


def m_true(beta):
    return np.log(ive(0, beta) / ive(1, beta))


if __name__ == "__main__":
    print("kappa_test is a rigorous upper bound on the Langevin Poincare constant")
    print("(explicit Eyring-Kramers test function); the eigen column cross-checks it")
    print("where the grid problem is well conditioned (beta <= 6).\n")
    print("beta   m_true    kappa_test   kappa (eigen)   kappa/(beta m^2/4)   "
          "E30-type m at c=1   ratio to m_true")
    rows = []
    for beta in (1, 2, 3, 4, 6, 8, 10, 12, 16):
        kx = kappa_explicit(beta)
        ke = kappa_eigen(beta) if beta <= 6 else float("nan")
        if beta <= 6:
            assert abs(kx - ke) <= 0.01 * kx, (kx, ke)
        mt = m_true(beta)
        eff = kx / (beta * mt * mt / 4)
        mE = 2 * np.arcsinh(np.sqrt(kx / beta))
        rows.append((beta, mt, kx, eff, mE))
        print(f"{beta:<5}  {mt:.5f}   {kx:.3e}    {ke:.3e}       {eff:.3e}            "
              f"{mE:.3e}          {mE / mt:.2e}")
    # exponential rate of kappa: log kappa / beta -> -2
    b1, b2 = rows[-2], rows[-1]
    rate = (np.log(b2[2]) - np.log(b1[2])) / (b2[0] - b1[0])
    print(f"\nfitted exponential rate d log(kappa)/d beta between beta=12 and 16: {rate:.3f}"
          "  (phase-slip prediction: -2)")
