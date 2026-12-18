"""Finite-stride companions to Codex's E33 (commit 32f92e3).

1. Numerical check of E33 (2) on a 1D diffusion: as h -> 0,
       (D/4 - N_2) / (2 h^2)  ->  E[ 3/4 f''^2 + V'' f'^2 ]       (Ric = 0 in 1D).
2. The one-sided lemma (note 06): if the one-step law satisfies a local
   Poincare inequality with constant C1 and the transfer a reverse local
   Poincare inequality with constant C2, then sup_a rho(a)^2 <= C/(1+C),
   C = C1 C2, and the gap obeys r^2 <= C. For CD(kappa, inf) diffusions
   C = exp(-2 kappa h), which is lossless. We compute sup_a rho(a)^2 on a
   convex potential and compare.
3. Codex's Z2 strip: add the one-sided criterion as a column between the
   E31 bridge criterion and the E32 averaged criterion.

Run: python3 -B independent/e33_finite_stride.py
"""
from math import log, tanh, sqrt, exp
import numpy as np


# ---------- reversible grid diffusion approximating L = d^2 - V' d ----------
def grid_chain(V, x, h):
    dx = x[1] - x[0]
    n = len(x)
    Q = np.zeros((n, n))
    v = V(x)
    for i in range(n - 1):
        Q[i, i + 1] = np.exp(-(v[i + 1] - v[i]) / 2) / dx ** 2
        Q[i + 1, i] = np.exp(-(v[i] - v[i + 1]) / 2) / dx ** 2
    Q[np.diag_indices(n)] = -Q.sum(axis=1)
    pi = np.exp(-v); pi /= pi.sum()
    s = np.sqrt(pi)
    Sym = (s[:, None] * Q) / s[None, :]
    Sym = 0.5 * (Sym + Sym.T)
    lam, vec = np.linalg.eigh(Sym)
    Psym = (vec * np.exp(h * lam)) @ vec.T
    P = (Psym / s[:, None]) * s[None, :]
    P = np.clip(P, 0, None); P /= P.sum(axis=1, keepdims=True)
    gap = -lam[-2]
    return P, pi, gap


def midpoint_terms(P, w, f):
    """D(f), N_1(f), N_2(f) and E Var(J_f | A) in E32/E33 notation."""
    q = P @ P
    Pf = P @ f
    D = w @ (q @ f ** 2 - (q @ f) ** 2)
    N1 = w @ (P @ Pf ** 2 - (q @ f) ** 2)
    mid = ((P * Pf[None, :]) @ P) / q            # M_a f (y) = E[Pf(X) | A=a, Y=y]
    N2 = w @ ((q * mid ** 2).sum(axis=1) - (q @ f) ** 2)
    J = mid - 0.5 * (f[None, :] + f[:, None])
    varJ = w @ ((q * J ** 2).sum(axis=1) - ((q * J).sum(axis=1)) ** 2)
    return D, N1, N2, varJ


def one_sided_rho2(P):
    """sup_a of the squared maximal correlation of (X, Y) given A = a."""
    best = 0.0
    for a in range(len(P)):
        J = P[a][:, None] * P
        r, c = J.sum(axis=1), J.sum(axis=0)
        keep_r, keep_c = r > 1e-300, c > 1e-300
        Jn = J[np.ix_(keep_r, keep_c)] / np.sqrt(np.outer(r[keep_r], c[keep_c]))
        sv = np.linalg.svd(Jn, compute_uv=False)
        best = max(best, sv[1] ** 2)
    return best


def part1():
    print("1. E33 (2) on V(x) = x^2/2 + 0.3 cos 2x, f(x) = sin x + x^2/3")
    V = lambda x: x ** 2 / 2 + 0.3 * np.cos(2 * x)
    V2 = lambda x: 1 - 1.2 * np.cos(2 * x)
    x = np.linspace(-6.5, 6.5, 1601)
    f = np.sin(x) + x ** 2 / 3
    f1 = np.cos(x) + 2 * x / 3
    f2 = -np.sin(x) + 2 / 3
    pi = np.exp(-V(x)); pi /= pi.sum()
    target = pi @ (0.75 * f2 ** 2 + V2(x) * f1 ** 2)
    print(f"   predicted limit E[3/4 f''^2 + V'' f'^2] = {target:.5f}")
    print("   h       (D/4 - N2)/(2h^2)   Richardson (linear in h)   identity residual")
    prev = None
    for h in (0.08, 0.04, 0.02, 0.01, 0.005):
        P, w, _ = grid_chain(V, x, h)
        D, N1, N2, varJ = midpoint_terms(P, w, f)
        lhs = 0.25 * D - N2
        q = P @ P
        rhs = 0.5 * (w @ (f - q @ f) ** 2) - varJ
        val = lhs / (2 * h * h)
        rich = "" if prev is None else f"{2 * val - prev:.5f}"
        prev = val
        print(f"   {h:<6}  {val:.5f}             {rich:<24}  {abs(lhs - rhs):.1e}")
    return target


def part2():
    print("\n2. One-sided lemma on the convex potential V = x^2/2 + 0.1 cos 2x"
          " (V'' >= kappa = 0.6)")
    kappa = 0.6
    V = lambda x: x ** 2 / 2 + 0.1 * np.cos(2 * x)
    x = np.linspace(-5, 5, 241)
    print("   h      sup rho(a)^2   CD bound e^{-2kh}/(1+e^{-2kh})   gap   gap bound from rho   kappa")
    rows = []
    for h in (0.2, 0.5, 1.0):
        P, w, gap = grid_chain(V, x, h)
        rho2 = one_sided_rho2(P)
        cd = exp(-2 * kappa * h) / (1 + exp(-2 * kappa * h))
        mbound = 0.5 * log((1 - rho2) / rho2) / h
        rows.append((h, rho2, cd, gap, mbound))
        print(f"   {h:<5}  {rho2:.5f}        {cd:.5f}                          {gap:.4f}  {mbound:.4f}             {kappa}")
    return rows


# ---------- Codex's Z2 strip (reimplemented from check_bridge_strip.py) ----------
def strip(width, electric, magnetic):
    idx = np.arange(1 << width)
    perimeter = np.array([2 * bin(i).count("1") + bin(i ^ (i << 1)).count("1")
                          for i in range(1 << width)])
    pop = np.array([bin(i).count("1") for i in range(1 << width)])
    chars = 1 - 2 * (pop[np.bitwise_and.outer(idx, idx)] % 2)
    bare = chars @ (tanh(electric) ** perimeter)
    half = np.exp(-magnetic * pop)
    transfer = half[:, None] * bare[np.bitwise_xor.outer(idx, idx)] * half
    vals, vecs = np.linalg.eigh(transfer)
    u = abs(vecs[:, -1])
    p = transfer / vals[-1] * u[None, :] / u[:, None]
    return p, u * u, vals / vals[-1]


def bridge_rho(p):
    best = 0.0
    for i in range(len(p)):
        for j in range(i + 1):
            joint = p[i, :, None] * p * p[None, :, j]
            norm = np.sqrt(joint.sum(axis=1)[:, None] * joint.sum(axis=0)[None, :])
            best = max(best, np.linalg.svd(joint / norm, compute_uv=False)[1])
    return best


def c2(p, w):
    from scipy.linalg import eigvalsh
    q = p @ p
    den = np.diag(w) - q.T @ np.diag(w) @ q
    num = np.zeros_like(p)
    for a in range(len(p)):
        j = p.T @ np.diag(p[a]) @ p
        num += w[a] * ((j / q[a]) @ j - np.outer(q[a], q[a]))
    return eigvalsh(num[1:, 1:], den[1:, 1:])[-1]


def part3():
    print("\n3. Z2 strip: three sufficient criteria vs the true gap (stride 1 unless noted)")
    print("   n  beta     E31 bridge rho  E31 bound   one-sided rho^2  one-sided bound   E32 sqrt(c2)  E32 bound   true gap")
    out = []
    for n, b, s in ((1, 1.6, 1), (3, 1.6, 1), (6, 1.6, 1), (6, 1.6, 2), (3, 0.8, 1), (6, 0.8, 1)):
        p, w, l = strip(n, b, b)
        ps = np.linalg.matrix_power(p, s)
        rho = bridge_rho(ps)
        e31 = np.arccosh(1 / (2 * rho)) / s if rho < 0.5 else 0.0
        r2 = one_sided_rho2(ps)
        one = 0.5 * log((1 - r2) / r2) / s if r2 < 0.5 else 0.0
        t = sqrt(c2(ps, w))
        e32 = 0.5 * log((1 - t) / t) / s if t < 0.5 else 0.0
        true = -log(l[-2])
        assert one <= true + 1e-7 and e32 <= true + 1e-7 and e31 <= true + 1e-7
        out.append((n, b, s, rho, e31, r2, one, t, e32, true))
        tag = f"{n}  {b:<4} s={s}"
        print(f"   {tag:<11} {rho:.5f}        {e31:.4f}      {r2:.5f}          {one:.4f}           {t:.6f}      {e32:.4f}     {true:.4f}")
    return out


if __name__ == "__main__":
    part1()
    part2()
    part3()
