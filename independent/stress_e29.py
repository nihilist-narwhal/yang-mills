"""Stress tests of the two constants in Codex's E29 (branch codex/yang-mills-recon,
commit 32f92e3), in any dimension d, with the radius-two metric of
orbit_curvature.py.

(1) Gauge curvature gain:   Ric_inf - 1/2 >= 2/q = 1/d   on horizontal vectors
    (q = 2d, torus sides >= 3). We search for configurations minimizing the
    smallest eigenvalue of the extra curvature.
(2) Wilson Hessian:         Hess S >= -C_d,  C_d = d/2 + sqrt(d(d-1)/2).
    We search for configurations minimizing the smallest eigenvalue of Hess S.
    The pi-flux configuration (every plaquette = -1) gives exactly -d.

Run: python3 -B independent/stress_e29.py
"""
import itertools
import math
import sys
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import orbit_curvature as oc  # noqa: E402


class LatticeD:
    def __init__(self, L, d):
        self.L, self.d = L, d
        coords = list(itertools.product(range(L), repeat=d))
        self.coords = coords
        self.site = {c: i for i, c in enumerate(coords)}
        self.V = len(coords)
        self.E = d * self.V
        self.src = np.repeat(np.arange(self.V), d)
        self.dst = np.array([self.shift(v, mu) for v in range(self.V) for mu in range(d)])
        pl = []
        for v in range(self.V):
            for mu, nu in itertools.combinations(range(d), 2):
                pl.append((d * v + mu, d * self.shift(v, mu) + nu,
                           d * self.shift(v, nu) + mu, d * v + nu))
        self.plaq = np.array(pl)

    def shift(self, v, mu):
        c = list(self.coords[v])
        c[mu] = (c[mu] + 1) % self.L
        return self.site[tuple(c)]


def pi_flux(lat):
    """U_{x,mu} = (-1)^{x_1+...+x_{mu-1}} * identity: every plaquette = -1 (L even)."""
    U = np.zeros((lat.E, 2, 2), dtype=complex)
    for v, c in enumerate(lat.coords):
        for mu in range(lat.d):
            U[lat.d * v + mu] = (-1) ** sum(c[:mu]) * np.eye(2)
    return U


def abelian(lat, rng):
    th = rng.uniform(0, 4 * np.pi, lat.E)
    return oc.expm_su2(np.outer(th, [0, 0, 1.0]))


def extra_curvature_min(lat, U):
    PH, Rg, Ron = oc.ricci_quotient(lat, U)
    Rinf, _ = oc.weighted_ricci(lat, U, PH, Ron)
    Bas = oc.horizontal_basis(PH)
    return np.linalg.eigvalsh(Bas.T @ (Rinf - 0.5 * PH) @ Bas)[0]


def hess_min(lat, U):
    return np.linalg.eigvalsh(oc.hessian_fast(lat, U))[0]


def local_search(lat, U, objective, rng, steps, scale):
    best = objective(lat, U)
    for _ in range(steps):
        trial = U @ oc.expm_su2(scale * rng.normal(size=(lat.E, 3)))
        val = objective(lat, trial)
        if val < best:
            U, best = trial, val
    return best, U


def main():
    rng = np.random.default_rng(32)
    out = []
    for d, L in ((3, 3), (3, 4), (4, 3)):
        lat = LatticeD(L, d)
        bound = 1 / d
        fams = {"Haar": oc.haar(lat.E, rng), "Abelian": abelian(lat, rng)}
        if L % 2 == 0:
            fams["pi-flux + small noise"] = pi_flux(lat) @ oc.expm_su2(0.05 * rng.normal(size=(lat.E, 3)))
        print(f"\n=== curvature gain, d={d}, L={L}, E29 bound 1/d = {bound:.4f}")
        for name, U in fams.items():
            v = extra_curvature_min(lat, U)
            print(f"  {name:<24} min extra curvature = {v:.4f}")
            out.append((d, L, name, v))
        steps = 30 if lat.E < 200 else 8
        for name in ("Haar", "Abelian"):
            best, _ = local_search(lat, fams[name], extra_curvature_min, rng, steps, 0.3)
            print(f"  local search from {name:<10} ({steps} steps)  min = {best:.4f}")
            assert best >= bound - 1e-9, "E29 curvature bound violated"
    for d, L in ((3, 4), (4, 4)):
        lat = LatticeD(L, d)
        Cd = d / 2 + math.sqrt(d * (d - 1) / 2)
        print(f"\n=== Wilson Hessian, d={d}, L={L}, E29 bound -C_d = {-Cd:.4f}, pi-flux value -d")
        vp = hess_min(lat, pi_flux(lat))
        print(f"  pi-flux                  lambda_min = {vp:.4f}")
        assert abs(vp + d) < 1e-3
        vh = hess_min(lat, oc.haar(lat.E, rng))
        print(f"  Haar                     lambda_min = {vh:.4f}")
        steps = 25 if d == 3 else 6
        for name, U0, sc in (("pi-flux", pi_flux(lat), 0.15), ("Haar", oc.haar(lat.E, rng), 0.3)):
            best, _ = local_search(lat, U0, hess_min, rng, steps, sc)
            print(f"  local search from {name:<8} ({steps} steps)  lambda_min = {best:.4f}")
            assert best >= -Cd - 1e-6, "E29 Hessian bound violated"


if __name__ == "__main__":
    main()
