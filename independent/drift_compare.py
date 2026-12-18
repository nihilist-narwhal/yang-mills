"""Compare the full block Lyapunov drift on the exact O(2) and O(3) rotor chains.

For U_B = exp(c S_B), at small c,
    F = L U_B / (c U_B |grad S_B|^2) = Delta S_B / |grad S_B|^2 + 2 D,
with D the first-order vacuum drift. F < 0 means the block Lyapunov function
decreases: the drift condition holds at that configuration.
O(2): S_B = 1 - cos phi, Delta S_B = 2 cos phi, |grad S_B|^2 = 2 sin^2 phi.
O(3): S_B = 1 - n0.n1,  Delta S_B = 4 n0.n1,  |grad S_B|^2 = 2 sin^2 phi.
We maximize D and F over the other rotors at fixed bond angle phi0.

Run: python3 -B independent/drift_compare.py [o2|o3] beta...
"""
import sys
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import drift_lemma as dl  # noqa: E402
import drift_o3 as d3  # noqa: E402


def o2(beta, phi0s, rng, K=15, starts=20):
    B, c, gap = dl.ground(4, K, 1 / beta)
    out = []
    for phi0 in phi0s:
        def DF(free):
            th = np.array([0.0, phi0, *free])
            D = dl.drift(B, c, th)
            return D, 2 * np.cos(phi0) / (2 * np.sin(phi0) ** 2) + 2 * D
        best = [-1e9, -1e9]
        for s in range(starts):
            x0 = rng.uniform(-np.pi, np.pi, 2)
            for k in (0, 1):
                r = minimize(lambda f: -DF(f)[k], x0, method="Nelder-Mead", options={"maxiter": 2000})
                best[k] = max(best[k], -r.fun)
        out.append((phi0, best[0], best[1]))
        print(f"O(2) N=4 beta={beta:<4} phi0={phi0:.3f}  worst D={best[0]:+.4f} (D/beta={best[0] / beta:+.4f})  worst F={best[1]:+.4f}", flush=True)
    return out


def o3(beta, phi0s, rng, lmax, starts=6, iters=250):
    st, keep, c, gap = d3.ground(3, lmax, 1 / beta)
    psi = d3.make_psi(st, keep, c, 3)
    out = []
    for phi0 in phi0s:
        best = [-1e9, -1e9]
        for s in range(starts):
            x0 = np.array([rng.uniform(0, np.pi), rng.uniform(-np.pi, np.pi)])
            for k in (0, 1):
                r = minimize(lambda f: -d3.bond_drift(psi, d3.config(phi0, f))[k], x0,
                             method="Nelder-Mead", options={"maxiter": iters, "xatol": 1e-4, "fatol": 1e-6})
                best[k] = max(best[k], -r.fun)
        out.append((phi0, best[0], best[1]))
        print(f"O(3) N=3 lmax={lmax} beta={beta:<4} phi0={phi0:.3f}  worst D={best[0]:+.4f} (D/beta={best[0] / beta:+.4f})  worst F={best[1]:+.4f}", flush=True)
    return out


if __name__ == "__main__":
    which = sys.argv[1]
    betas = [float(b) for b in sys.argv[2:]]
    rng = np.random.default_rng(13)
    phi0s = (np.pi / 2, 2.0, 2.6)
    for beta in betas:
        if which == "o2":
            o2(beta, phi0s, rng)
        else:
            o3(beta, phi0s, rng, lmax=8 if beta <= 2 else 11)
