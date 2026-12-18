"""Conjecture H: for SU(2) Wilson S = sum_p (1 - Re tr U_p / 2) with the
radius-two metric, Hess S >= -d, with equality at pi-flux.

Analytic Hessian. For U_e(t) = U_e exp(t X_e) and plaquette
U_p = U1 U2 U3^-1 U4^-1, moving all exponentials to the right gives
U_p(t) = U_p e^{tY1} e^{tY2} e^{tY3} e^{tY4}, with
  Y1 = Ad(U4 U3 U2^-1) X1, Y2 = Ad(U4 U3) X2, Y3 = -Ad(U4 U3) X3, Y4 = -Ad(U4) X4.
BCH: U_p(t) = U_p exp(t Y + t^2 Z / 2 + O(t^3)), Y = sum Y_k,
Z = sum_{j<k} Y_j x Y_k. With U_p = w0 + 2 w.T,
  d^2/dt^2 (1 - Re tr U_p(t)/2) = w0 |Y|^2 / 4 + (1/2) w . Z  (true cross product; see crossm note)
(sign checked against finite differences in check_against_fd).

Run: python3 -B independent/conjecture_h.py
"""
import itertools
import math
import sys
import time
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import orbit_curvature as oc  # noqa: E402
from stress_e29 import LatticeD, pi_flux  # noqa: E402

EPSM = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    EPSM[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])


def crossm(w):
    """Returns -[w]_x (the NEGATIVE of the cross-product matrix), batched.
    The minus sign in the Hessian assembly below compensates, so the
    assembled Hessian is correct (checked against finite differences);
    the true formula is +1/2 w . Z (see E34 section 4)."""
    return -np.einsum("abc,...b->...ac", EPSM, w)


def dag(A):
    return np.conj(np.swapaxes(A, -1, -2))


def plaquette_blocks(lat, U):
    """Per-plaquette 12x12 Hessian blocks (P,4,3,4,3) and the link ids."""
    U1, U2, U3, U4 = (U[lat.plaq[:, k]] for k in range(4))
    W = U1 @ U2 @ dag(U3) @ dag(U4)
    w0 = 0.5 * np.trace(W, axis1=-2, axis2=-1).real
    w = -np.einsum("pij,aji->pa", W, oc.T).real
    M = np.stack([
        oc.adjoint(U4 @ U3 @ dag(U2)),
        oc.adjoint(U4 @ U3),
        -oc.adjoint(U4 @ U3),
        -oc.adjoint(U4),
    ], axis=1)  # (P,4,3,3)
    # w0/4 |Y|^2
    B = 0.25 * w0[:, None, None, None, None] * np.einsum("pkab,plac->pkblc", M, M)
    # -1/2 w . (Y_j x Y_k) for j<k, with w . (Y_j x Y_k) = X_j^T M_j^T [w]_x^T M_k X_k
    Wx = crossm(w)  # (P,3,3)
    for j, k in itertools.combinations(range(4), 2):
        C = -0.5 * np.einsum("pab,pac,pcd->pbd", M[:, j], np.swapaxes(Wx, 1, 2), M[:, k])
        B[:, j, :, k, :] += 0.5 * C
        B[:, k, :, j, :] += 0.5 * np.swapaxes(C, 1, 2)
    return B


def hessian(lat, U):
    n = 3 * lat.E
    H = np.zeros((lat.E, 3, lat.E, 3))
    B = plaquette_blocks(lat, U)
    for k in range(4):
        for l in range(4):
            np.add.at(H, (lat.plaq[:, k][:, None, None], np.arange(3)[None, :, None],
                          lat.plaq[:, l][:, None, None], np.arange(3)[None, None, :]),
                      B[:, k, :, l, :])
    return H.reshape(n, n)


def lam_min(lat, U):
    return np.linalg.eigvalsh(hessian(lat, U))[0]


def uniform_flux(lat, n_planes, rng=None):
    """Abelian (T3) configuration with n_{mu nu} * 4 pi / L^2 flux per plaquette
    in plane (mu, nu), built by superposing Landau-gauge fields per plane."""
    L, d = lat.L, lat.d
    ang = np.zeros(lat.E)
    for (mu, nu), n in n_planes.items():
        phi = 4 * np.pi * n / L ** 2
        for v, c in enumerate(lat.coords):
            ang[d * v + nu] += phi * c[mu]
            if c[mu] == L - 1:
                ang[d * v + mu] -= phi * L * c[nu]
    U = oc.expm_su2(np.outer(ang, [0, 0, 1.0]))
    return U


def check_against_fd(lat, rng):
    for _ in range(3):
        U = oc.haar(lat.E, rng)
        Ha = hessian(lat, U)
        Hf = oc.hessian_fast(lat, U)
        assert np.max(np.abs(Ha - Hf)) < 1e-4, np.max(np.abs(Ha - Hf))


def anneal(lat, U, steps, rng, scale0=0.5, temp0=0.02):
    """Single-link moves minimizing lambda_min, with a short annealing phase."""
    cur = lam_min(lat, U)
    best, bestU = cur, U.copy()
    for t in range(steps):
        frac = t / steps
        scale = scale0 * (1 - frac) + 0.02
        temp = temp0 * max(0.0, 1 - 2 * frac)
        e = rng.integers(lat.E)
        trial = U.copy()
        trial[e] = trial[e] @ oc.expm_su2(scale * rng.normal(size=3))
        val = lam_min(lat, trial)
        if val < cur or (temp > 0 and rng.random() < math.exp(-(val - cur) / temp)):
            U, cur = trial, val
            if cur < best:
                best, bestU = cur, U.copy()
    return best, bestU


def q8_random(lat, rng):
    """Links drawn from the quaternion group {+-1, +-i sigma_a}."""
    els = [np.eye(2, dtype=complex), -np.eye(2, dtype=complex)]
    for s in oc.SIG:
        els += [1j * s, -1j * s]
    idx = rng.integers(8, size=lat.E)
    return np.array([els[i] for i in idx])


def main():
    rng = np.random.default_rng(2026)
    check_against_fd(LatticeD(3, 3), rng)
    print("analytic Hessian matches finite differences")

    # 1. pi-flux: value and perturbation scaling
    for d in (2, 3, 4):
        lat = LatticeD(4, d)
        U0 = pi_flux(lat)
        l0 = lam_min(lat, U0)
        print(f"\n[pi-flux] d={d}: lambda_min = {l0:.6f}  (conjecture: {-d})")
        assert abs(l0 + d) < 1e-9
        worst = {}
        for eps in (0.2, 0.1, 0.05, 0.025):
            vals = []
            for _ in range(12 if d < 4 else 4):
                eta = rng.normal(size=(lat.E, 3))
                vals.append(lam_min(lat, U0 @ oc.expm_su2(eps * eta)) + d)
            worst[eps] = min(vals)
        print("  min over random directions of lambda_min + d, by eps:",
              {k: round(v, 6) for k, v in worst.items()})
        print("  ratio to eps^2:", {k: round(v / k ** 2, 4) for k, v in worst.items()})

    # 2. Abelian uniform-flux scan (all plane fluxes on the 4^3 torus)
    lat = LatticeD(4, 3)
    t0 = time.time()
    res = []
    for n12, n13, n23 in itertools.product(range(16), repeat=3):
        U = uniform_flux(lat, {(0, 1): n12, (0, 2): n13, (1, 2): n23})
        res.append((lam_min(lat, U), (n12, n13, n23)))
    res.sort()
    print(f"\n[Abelian uniform flux, d=3, L=4, 4096 flux triples, {time.time() - t0:.0f}s]")
    for v, ns in res[:5]:
        print(f"  flux numbers {ns}: lambda_min = {v:.6f}")
    assert res[0][0] >= -3 - 1e-9

    # 3. Quaternion-group configurations
    vals = [lam_min(lat, q8_random(lat, rng)) for _ in range(300)]
    print(f"\n[Q8 random configurations, d=3, L=4, 300 samples] min lambda_min = {min(vals):.6f}")

    # 4. Annealing from several starts
    for d, L, steps in ((3, 4, 3000), (3, 6, 250), (4, 4, 100)):
        lat = LatticeD(L, d)
        starts = {"Haar": oc.haar(lat.E, rng),
                  "pi-flux+noise": pi_flux(lat) @ oc.expm_su2(0.3 * rng.normal(size=(lat.E, 3))),
                  "Q8": q8_random(lat, rng)}
        for name, U in starts.items():
            t0 = time.time()
            best, _ = anneal(lat, U, steps, rng)
            print(f"[anneal d={d} L={L} from {name:<14} {steps} steps, {time.time() - t0:.0f}s]"
                  f" best lambda_min = {best:.6f}  (bound -d = {-d})")
            assert best >= -d - 1e-9, "Conjecture H violated"


if __name__ == "__main__":
    main()
