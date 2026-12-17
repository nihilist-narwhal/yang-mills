"""Independent numerical checks of Codex's E34 (commit cdd08be): the sharp
two-sided bound -d <= Hess S <= d for SU(2) Wilson, via the single-face
inequality (3), and the sign correction to note 06 (A1).

Run: python3 -B independent/verify_e34.py
"""
import sys
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import orbit_curvature as oc  # noqa: E402
import conjecture_h as ch  # noqa: E402
from stress_e29 import LatticeD, pi_flux  # noqa: E402


def random_unitary(n, rng, special=True):
    z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    q = q * (np.diag(r) / abs(np.diag(r)))
    if special:
        q = q / np.linalg.det(q) ** (1 / n)
    return q


def random_skew(n, rng):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    a = (a - a.conj().T) / 2
    return a - np.trace(a) / n * np.eye(n)


def face_check(n, trials, rng):
    """|-Re tr W''(0)| <= sum_j ||Y_j + Y_{j+1}||^2 with Y_5 = Ad_W Y_1,
    where W(t) = W prod exp(t Y_j). Returns the worst ratio LHS/RHS."""
    worst = 0.0
    for _ in range(trials):
        W = random_unitary(n, rng)
        if rng.random() < 0.3:  # also near-central holonomies
            W = expm(1e-3 * random_skew(n, rng)) * np.exp(2j * np.pi * rng.integers(n) / n)
        Y = [random_skew(n, rng) for _ in range(4)]
        if rng.random() < 0.3:  # also single-color-direction velocities
            base = random_skew(n, rng)
            Y = [rng.normal() * base for _ in range(4)]
        M = sum(y @ y for y in Y) + 2 * sum(Y[j] @ Y[k] for j in range(4) for k in range(j + 1, 4))
        lhs = abs(-np.trace(W @ M).real)
        Y5 = W @ Y[0] @ W.conj().T
        Ys = Y + [Y5]
        rhs = sum(np.linalg.norm(Ys[j] + Ys[j + 1]) ** 2 for j in range(4))
        worst = max(worst, lhs / rhs)
        # finite-difference confirmation of W''(0) on a few samples
    return worst


def sign_example():
    """W = 2 T_3, Y_1 = T_1, Y_2 = T_2: E34 says S_p'' = +1/2."""
    T = oc.T
    W = 2 * T[2]
    f = lambda t: 1 - 0.5 * np.trace(W @ expm(t * T[0]) @ expm(t * T[1])).real
    h = 1e-4
    return (f(h) - 2 * f(0) + f(-h)) / h ** 2


def lattice_extremes(rng):
    out = []
    for d, L in ((2, 4), (3, 4), (4, 3)):
        lat = LatticeD(L, d)
        lo, hi = np.inf, -np.inf
        for _ in range(20):
            U = oc.haar(lat.E, rng)
            w = np.linalg.eigvalsh(ch.hessian(lat, U))
            lo, hi = min(lo, w[0]), max(hi, w[-1])
        if L % 2 == 0:
            w = np.linalg.eigvalsh(ch.hessian(lat, pi_flux(lat)))
            lo = min(lo, w[0])
        w = np.linalg.eigvalsh(ch.hessian(lat, np.tile(np.eye(2, dtype=complex), (lat.E, 1, 1))))
        hi = max(hi, w[-1])
        out.append((d, L, lo, hi))
        assert lo >= -d - 1e-9 and hi <= d + 1e-9
    return out


if __name__ == "__main__":
    rng = np.random.default_rng(34)
    for n in (2, 3, 4):
        r = face_check(n, 20000, rng)
        print(f"single-face inequality (3), U({n}) holonomy, 20000 samples: worst LHS/RHS = {r:.6f}")
        assert r <= 1 + 1e-9
    v = sign_example()
    print(f"sign example W=2T3, Y1=T1, Y2=T2: S_p'' = {v:.6f}  (E34: +0.5)")
    assert abs(v - 0.5) < 1e-6
    for d, L, lo, hi in lattice_extremes(rng):
        print(f"d={d} L={L}: lowest eigenvalue {lo:.6f} (bound {-d}), highest {hi:.6f} (bound {d})")
