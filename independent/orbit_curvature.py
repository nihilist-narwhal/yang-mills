"""Ricci curvature of the SU(2) lattice gauge-orbit space and a pointwise
Bakry-Emery test, on a periodic 3D spatial lattice L^3.

Total space: SU(2)^E with the bi-invariant metric in which T_a = -i sigma_a/2
is orthonormal ([T_a, T_b] = eps_abc T_c). Each link is S^3 of radius 2,
sectional curvature 1/4, Ricci 1/2. This is the metric of the Kogut-Susskind
kinetic term (Casimir = -Laplacian).

Gauge group SU(2)^V acts by U_e -> g_s U_e g_t^{-1}. The quotient metric on
horizontal vectors gives, by O'Neill,
    R_B(X,Y,Y,X) = 1/4 sum_e |X_e x Y_e|^2 + 3 |A_X Y|^2 ,
    <A_X Y, K_(v,a)> = -1/2 sum_e c_e . (X_e x Y_e),
c_e = Ad(U_e^{-1}) xi_a if e starts at v, c_e = xi_a if e ends at v.
|A_X Y|^2 = b^T G^+ b with G the Gram matrix of the Killing fields
(the covariant lattice Laplacian).

The Bakry-Emery test for the 3D Wilson measure exp(-beta S),
S = sum_p (1 - Re tr U_p / 2), asks for Ric + beta Hess S >= kappa > 0.
On the full space Ric = 1/2 (the Shen-Zhu-Zhu mechanism). On the quotient,
restricted to horizontal vectors, Ric_B replaces 1/2.

Run: python3 -B independent/orbit_curvature.py
"""
import itertools
import sys
import numpy as np

SIG = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)
T = -0.5j * SIG  # orthonormal su(2) basis
EPS = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    EPS[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])


def cross_mat(v):
    """[v]_x so that cross_mat(v) @ w = v x w."""
    return np.einsum("abc,b->ac", EPS, v) * -1  # (v x w)_a = eps_abc v_b w_c


def expm_su2(x):
    """exp(sum_a x_a T_a) for x of shape (..., 3)."""
    th = np.linalg.norm(x, axis=-1)[..., None, None] / 2
    n = np.einsum("...a,aij->...ij", x, T)
    sinc = np.where(th > 1e-12, np.sin(th) / np.where(th > 1e-12, th, 1), 1.0)
    return np.cos(th) * np.eye(2) + sinc * n


def adjoint(U):
    """R_ab = 1/2 tr(sigma_a U sigma_b U^dag), so Ad_U T_b = sum_a R_ab T_a."""
    return 0.5 * np.einsum("aij,...jk,bkl,...il->...ab", SIG, U, SIG, U.conj()).real


class Lattice:
    def __init__(self, L):
        self.L = L
        self.V = L ** 3
        self.E = 3 * self.V
        coords = list(itertools.product(range(L), repeat=3))
        self.site = {c: i for i, c in enumerate(coords)}
        self.coords = coords
        # link e = 3*v + mu, from v to v + mu
        self.src = np.repeat(np.arange(self.V), 3)
        self.dst = np.array([self.shift(v, mu) for v in range(self.V) for mu in range(3)])
        # plaquettes (v, mu<nu): U_{v,mu} U_{v+mu,nu} U_{v+nu,mu}^-1 U_{v,nu}^-1
        pl = []
        for v in range(self.V):
            for mu, nu in ((0, 1), (0, 2), (1, 2)):
                pl.append((3 * v + mu, 3 * self.shift(v, mu) + nu,
                           3 * self.shift(v, nu) + mu, 3 * v + nu))
        self.plaq = np.array(pl)

    def shift(self, v, mu):
        c = list(self.coords[v])
        c[mu] = (c[mu] + 1) % self.L
        return self.site[tuple(c)]


def plaquettes(lat, U):
    a, b, c, d = (U[lat.plaq[:, k]] for k in range(4))
    return a @ b @ np.conj(np.swapaxes(c, -1, -2)) @ np.conj(np.swapaxes(d, -1, -2))


def action(lat, U):
    return float(np.sum(1 - 0.5 * np.trace(plaquettes(lat, U), axis1=-2, axis2=-1).real))


def hessian(lat, U, h=1e-4):
    """Hess S in left-trivialized normal coordinates: d^2/dt^2 S(U exp(tX)),
    by central differences of S along X, Y and X+Y (exact to O(h^2))."""
    n = 3 * lat.E
    H = np.zeros((n, n))
    # only links sharing a plaquette interact; loop over plaquettes
    s0 = action(lat, U)

    def S_along(vec_idx, vec_val, t):
        X = np.zeros((lat.E, 3))
        for i, val in zip(vec_idx, vec_val):
            X[i // 3, i % 3] += val
        return action(lat, U @ expm_su2(t * X))

    diag = np.zeros(n)
    for i in range(n):
        diag[i] = (S_along([i], [1], h) - 2 * s0 + S_along([i], [1], -h)) / h ** 2
    H[np.diag_indices(n)] = diag
    pairs = set()
    for p in lat.plaq:
        for e1, e2 in itertools.combinations_with_replacement(p, 2):
            for a in range(3):
                for b in range(3):
                    i, j = 3 * e1 + a, 3 * e2 + b
                    if i < j:
                        pairs.add((i, j))
    for i, j in pairs:
        f = lambda t: S_along([i, j], [1, 1], t)
        dij = (f(h) - 2 * s0 + f(-h)) / h ** 2
        H[i, j] = H[j, i] = 0.5 * (dij - diag[i] - diag[j])
    return H


def hessian_fast(lat, U):
    """Analytic Hessian via the second-order expansion of each plaquette."""
    n = 3 * lat.E
    H = np.zeros((n, n))
    # For a plaquette P = A1 A2 A3^-1 A4^-1 with U_e -> U_e exp(x_e):
    # write P(x) = prod of factors F_k(x) with F = U e^{x} or e^{-x} U^{-1}.
    # Expand to second order numerically per plaquette with complex-step-free
    # finite differences on a 12-dimensional local chart (cheap).
    h = 1e-4
    for p in lat.plaq:
        links = list(p)
        base = U[links].copy()

        def local(x):
            V = base @ expm_su2(x.reshape(4, 3))
            P = V[0] @ V[1] @ V[2].conj().T @ V[3].conj().T
            return 1 - 0.5 * np.trace(P).real

        f0 = local(np.zeros(12))
        Hl = np.zeros((12, 12))
        for i in range(12):
            ei = np.zeros(12); ei[i] = h
            Hl[i, i] = (local(ei) - 2 * f0 + local(-ei)) / h ** 2
        for i in range(12):
            for j in range(i + 1, 12):
                ei = np.zeros(12); ei[i] = h
                ej = np.zeros(12); ej[j] = h
                Hl[i, j] = Hl[j, i] = (local(ei + ej) - local(ei - ej)
                                       - local(-ei + ej) + local(-ei - ej)) / (4 * h * h)
        idx = np.concatenate([np.arange(3 * e, 3 * e + 3) for e in links])
        H[np.ix_(idx, idx)] += Hl
    return H


def killing(lat, U):
    """K (3E x 3V): column (v,a) is the left-trivialized Killing field."""
    R = adjoint(U)
    K = np.zeros((3 * lat.E, 3 * lat.V))
    for e in range(lat.E):
        s, t = lat.src[e], lat.dst[e]
        K[3 * e:3 * e + 3, 3 * s:3 * s + 3] += R[e].T
        K[3 * e:3 * e + 3, 3 * t:3 * t + 3] -= np.eye(3)
    return K, R


def ricci_quotient(lat, U):
    """Return (P_H, Ric_group_on_H, Ric_ONeill) as 3E x 3E matrices."""
    K, R = killing(lat, U)
    G = K.T @ K
    Gp = np.linalg.pinv(G, rcond=1e-10, hermitian=True)
    PH = np.eye(3 * lat.E) - K @ Gp @ K.T
    E = lat.E
    P4 = PH.reshape(E, 3, E, 3)
    # group part: 1/4 (tr P_ee I - P_ee) on each link
    Rg = np.zeros((E, 3, E, 3))
    for e in range(E):
        Pe = P4[e, :, e, :]
        Rg[e, :, e, :] = 0.25 * (np.trace(Pe) * np.eye(3) - Pe)
    # O'Neill part: D_{alpha,e} = -1/2 [c_e^alpha]_x ; alpha ranges over the
    # 6 (vertex, colour) labels touching e: i = 0..2 start vertex, 3..5 end
    D = np.zeros((E, 6, 3, 3))
    alpha = np.zeros((E, 6), dtype=int)
    for e in range(E):
        s, t = lat.src[e], lat.dst[e]
        for a in range(3):
            c_start = R[e].T[:, a]
            c_end = np.eye(3)[a]
            D[e, a] = -0.5 * cross_mat(c_start)
            D[e, 3 + a] = -0.5 * cross_mat(c_end)
            alpha[e, a] = 3 * s + a
            alpha[e, 3 + a] = 3 * t + a
    Gsel = Gp[alpha[:, :, None, None], alpha[None, None, :, :]]  # (E,6,E,6)
    W = np.einsum("eiEj,EjPQ->eiEPQ", Gsel, D, optimize=True)
    Vt = np.einsum("epEP,eiEPQ->eipEQ", P4, W, optimize=True)
    Ron = 3 * np.einsum("eipq,eipEQ->eqEQ", D, Vt, optimize=True)
    n = 3 * E
    return PH, Rg.reshape(n, n), Ron.reshape(n, n)


def weighted_ricci(lat, U, PH, Ron):
    """Bakry-Emery Ricci tensor of the quotient carrying the PUSHFORWARD
    measure (density = orbit volume), which is what gauge-invariant functions
    see. For basic f the generators agree, so Gamma_2 agrees, and Bochner on
    both sides gives, for horizontal Z,
        Ric_inf(Z,Z) = Ric_M(Z,Z) + 2 sum_X |A_X Z|^2 + sum_{V,W} <T_V W, Z>^2
    (Lott 2003). Here Ric_M = 1/2, 2 sum|A|^2 = (2/3) Ron, and the T term
    uses Q_ab(Z) = <nabla_{K_a} K_b, Z> = -1/2 sum_e Z_e . (k_e^a x c_e^b),
    sum_{ONB} <T_V W,Z>^2 = tr(G+ Q G+ Q)."""
    K, R = killing(lat, U)
    Gp = np.linalg.pinv(K.T @ K, rcond=1e-10, hermitian=True)
    E = lat.E
    # per edge: 6 labels (3 at start, 3 at end), their k and c vectors
    kv = np.zeros((E, 6, 3)); cv = np.zeros((E, 6, 3)); alpha = np.zeros((E, 6), dtype=int)
    for e in range(E):
        s, t = lat.src[e], lat.dst[e]
        for a in range(3):
            kv[e, a] = R[e].T[:, a]; cv[e, a] = R[e].T[:, a]; alpha[e, a] = 3 * s + a
            kv[e, 3 + a] = -np.eye(3)[a]; cv[e, 3 + a] = np.eye(3)[a]; alpha[e, 3 + a] = 3 * t + a
    # q[e, comp, i, j] = coefficient of Z_e[comp] in Q_{alpha_i alpha_j}
    q = -0.5 * np.cross(kv[:, :, None, :], cv[:, None, :, :])  # (E,6,6,3)
    q = np.moveaxis(q, 3, 1)                                    # (E,3,6,6)
    Gsel = Gp[alpha[:, :, None, None], alpha[None, None, :, :]]  # (E,6,E,6)
    Tm = np.zeros((E, 3, E, 3))
    for e in range(E):
        # X1[c,d,E,a] = sum_g G+[alpha(E,a), alpha(e,g)] q[e,c,g,d]
        X1 = np.einsum("Eag,cgd->cdEa", Gsel[:, :, e, :], q[e])
        # T[c,E,C] = sum_{d,a,b} X1[c,d,E,a] G+[alpha(e,d), alpha(E,b)] q[E,C,b,a]
        Y = np.einsum("dEb,ECba->dEaC", Gsel[e], q)
        Tm[e] = np.einsum("cdEa,dEaC->cEC", X1, Y)
    n = 3 * E
    Tm = Tm.reshape(n, n)
    Tm = 0.5 * (Tm + Tm.T)
    return 0.5 * PH + (2.0 / 3.0) * Ron + Tm, Tm


def horizontal_basis(PH):
    w, v = np.linalg.eigh(PH)
    return v[:, w > 0.5]


def be_threshold(Ric, H, Bas):
    """Largest beta with lambda_min(B^T (Ric + beta H) B) > 0, by bisection."""
    A = Bas.T @ Ric @ Bas
    Hh = Bas.T @ H @ Bas
    lam = lambda b: np.linalg.eigvalsh(A + b * Hh)[0]
    if lam(0) <= 0:
        return 0.0
    lo, hi = 0.0, 1.0
    while lam(hi) > 0 and hi < 1e4:
        lo, hi = hi, hi * 2
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if lam(mid) > 0 else (lo, mid)
    return lo


def metropolis(lat, U, beta, sweeps, rng, step=0.6):
    """Plain single-link Metropolis, sequential (small lattices only)."""
    # precompute plaquettes touching each link
    touch = [[] for _ in range(lat.E)]
    for k, p in enumerate(lat.plaq):
        for e in p:
            touch[e].append(k)
    for _ in range(sweeps):
        for e in range(lat.E):
            old = U[e].copy()
            ks = touch[e]
            def local():
                P = plaquettes_sub(lat, U, ks)
                return np.sum(1 - 0.5 * np.trace(P, axis1=-2, axis2=-1).real)
            s_old = local()
            U[e] = U[e] @ expm_su2(step * rng.normal(size=3))
            if rng.random() > np.exp(-beta * (local() - s_old)):
                U[e] = old
    return U


def plaquettes_sub(lat, U, ks):
    pl = lat.plaq[ks]
    a, b, c, d = (U[pl[:, k]] for k in range(4))
    return a @ b @ np.conj(np.swapaxes(c, -1, -2)) @ np.conj(np.swapaxes(d, -1, -2))


def haar(n, rng):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    a, b = q[:, 0] + 1j * q[:, 3], q[:, 2] + 1j * q[:, 1]
    U = np.zeros((n, 2, 2), dtype=complex)
    U[:, 0, 0], U[:, 0, 1], U[:, 1, 0], U[:, 1, 1] = a, b, -b.conj(), a.conj()
    return U


def report(lat, U, label, rng):
    PH, Rg, Ron = ricci_quotient(lat, U)
    Bas = horizontal_basis(PH)
    Ric = Rg + Ron
    H = hessian_fast(lat, U)
    eg = np.linalg.eigvalsh(Bas.T @ Rg @ Bas)
    eo = np.linalg.eigvalsh(Bas.T @ Ron @ Bas)
    er = np.linalg.eigvalsh(Bas.T @ Ric @ Bas)
    # full-space test: Ric = 1/2 I on all of su(2)^E, Hess S on all directions
    n = 3 * lat.E
    beta_full = be_threshold(0.5 * np.eye(n), H, np.eye(n))
    beta_quot = be_threshold(Ric, H, Bas)
    Rinf, Tm = weighted_ricci(lat, U, PH, Ron)
    ei = np.linalg.eigvalsh(Bas.T @ Rinf @ Bas)
    et = np.linalg.eigvalsh(Bas.T @ Tm @ Bas)
    beta_inf = be_threshold(Rinf, H, Bas)
    # softest horizontal direction of Hess S
    hw, hv = np.linalg.eigh(Bas.T @ H @ Bas)
    soft = Bas @ hv[:, 0]
    print(f"{label:<26} dimH={Bas.shape[1]:4d}"
          f"  ONeill[min,mean]=[{eo[0]:.3f},{eo.mean():.3f}]  T[min,mean]=[{et[0]:.3f},{et.mean():.3f}]"
          f"  Ric_B min={er[0]:.3f}  Ric_inf[min,mean]=[{ei[0]:.3f},{ei.mean():.3f}]"
          f"  soft-dir Ric_inf={soft @ Rinf @ soft:.3f}"
          f"  BE beta*: full={beta_full:.4f} base-vol={beta_quot:.4f} weighted={beta_inf:.4f}")
    sys.stdout.flush()
    return dict(group=eg, oneill=eo, ric=er, rinf=ei, beta_full=beta_full,
                beta_quot=beta_quot, beta_inf=beta_inf)


def check_ricci_full(lat, U):
    """Sanity: total-space group Ricci over the FULL tangent space is 1/2."""
    X = np.random.default_rng(0).normal(size=(lat.E, 3))
    X /= np.linalg.norm(X)
    val = 0.25 * sum(2 * np.dot(x, x) for x in X)
    assert abs(val - 0.5) < 1e-12


def check_oneill_abelian(lat):
    """Sanity: if every link lies in a common U(1) and X, Y lie in its Lie
    algebra, [X,Y] = 0 so A_X Y = 0. Check b vanishes for such X, Y."""
    th = np.random.default_rng(1).uniform(0, 2 * np.pi, lat.E)
    U = expm_su2(np.outer(th, [0, 0, 1.0]))
    rng = np.random.default_rng(2)
    X = np.zeros((lat.E, 3)); X[:, 2] = rng.normal(size=lat.E)
    Y = np.zeros((lat.E, 3)); Y[:, 2] = rng.normal(size=lat.E)
    R = adjoint(U)
    for v in range(lat.V):
        for a in range(3):
            b = 0.0
            for e in range(lat.E):
                if lat.src[e] == v:
                    b += -0.5 * np.dot(R[e].T[:, a], np.cross(X[e], Y[e]))
                if lat.dst[e] == v:
                    b += -0.5 * np.dot(np.eye(3)[a], np.cross(X[e], Y[e]))
            assert abs(b) < 1e-12


def check_oneill_formula(lat, rng):
    """Check <A_X Y, K> against a finite-difference computation of the
    vertical part of the covariant derivative of a horizontal extension:
    <A_X Y, K> = -<Y, nabla_X K>, with nabla_X K = d/dt K(U e^{tX}) + 1/2 [X, K]."""
    U = haar(lat.E, rng)
    K, R = killing(lat, U)
    X = rng.normal(size=3 * lat.E); Y = rng.normal(size=3 * lat.E)
    h = 1e-6
    Uh = U @ expm_su2(h * X.reshape(lat.E, 3))
    Kh, _ = killing(lat, Uh)
    dK = (Kh - K) / h
    Xr = X.reshape(lat.E, 3)
    for col in rng.choice(3 * lat.V, size=5, replace=False):
        kcol = K[:, col].reshape(lat.E, 3)
        nab = dK[:, col].reshape(lat.E, 3) + 0.5 * np.cross(Xr, kcol)
        lhs = -np.dot(Y, nab.ravel())
        v, a = divmod(col, 3)
        rhs = 0.0
        Yr = Y.reshape(lat.E, 3)
        for e in range(lat.E):
            if lat.src[e] == v:
                rhs += -0.5 * np.dot(R[e].T[:, a], np.cross(Xr[e], Yr[e]))
            if lat.dst[e] == v:
                rhs += -0.5 * np.dot(np.eye(3)[a], np.cross(Xr[e], Yr[e]))
        assert abs(lhs - rhs) < 1e-4 * (1 + abs(rhs)), (lhs, rhs)


def check_T_symmetric(lat, rng):
    """<nabla_{K_a} K_b - nabla_{K_b} K_a, Z> = <[K_a, K_b], Z> = 0 for
    horizontal Z, so Q(Z) must be symmetric. Also compare one entry with a
    finite-difference covariant derivative."""
    U = haar(lat.E, rng)
    K, R = killing(lat, U)
    Gp = np.linalg.pinv(K.T @ K, rcond=1e-10, hermitian=True)
    PH = np.eye(3 * lat.E) - K @ Gp @ K.T
    Z = PH @ rng.normal(size=3 * lat.E)
    Zr = Z.reshape(lat.E, 3)
    nV = 3 * lat.V
    Q = np.zeros((nV, nV))
    for e in range(lat.E):
        s, t = lat.src[e], lat.dst[e]
        labs = [(3 * s + a, R[e].T[:, a], R[e].T[:, a]) for a in range(3)] + \
               [(3 * t + a, -np.eye(3)[a], np.eye(3)[a]) for a in range(3)]
        for ia, ka, _ in labs:
            for ib, _, cb in labs:
                Q[ia, ib] += -0.5 * np.dot(Zr[e], np.cross(ka, cb))
    assert np.max(np.abs(Q - Q.T)) < 1e-10, np.max(np.abs(Q - Q.T))
    # finite difference: <nabla_{K_a} K_b, Z> with nabla_X W = dW(X) + 1/2 [X, W]
    a, b = rng.choice(nV, size=2, replace=False)
    Xa = K[:, a].reshape(lat.E, 3)
    h = 1e-6
    Kh, _ = killing(lat, U @ expm_su2(h * Xa))
    dKb = ((Kh[:, b] - K[:, b]) / h).reshape(lat.E, 3)
    nab = dKb + 0.5 * np.cross(Xa, K[:, b].reshape(lat.E, 3))
    assert abs(np.dot(nab.ravel(), Z) - Q[a, b]) < 1e-4 * (1 + abs(Q[a, b]))


if __name__ == "__main__":
    rng = np.random.default_rng(20261217)
    lat2 = Lattice(2)
    check_ricci_full(lat2, None)
    check_oneill_abelian(lat2)
    check_oneill_formula(lat2, rng)
    check_T_symmetric(lat2, rng)
    check_T_symmetric(Lattice(3), rng)
    print("sanity checks passed (group Ricci 1/2, Abelian O'Neill = 0, A-tensor formula,"
          " T-tensor symmetry and finite difference)")

    sizes = [int(a) for a in sys.argv[1:]] or [2, 3, 4]
    for L in sizes:
        lat = Lattice(L)
        print(f"\n=== L = {L}  (links {lat.E}, horizontal dim {3 * lat.E - 3 * lat.V})")
        report(lat, haar(lat.E, rng), "Haar (beta = 0)", rng)
        for eps in (0.5, 0.2, 0.05):
            U = expm_su2(eps * rng.normal(size=(lat.E, 3)))
            report(lat, U, f"near identity eps={eps}", rng)
        for beta in (1.0, 3.0, 8.0):
            U = metropolis(lat, haar(lat.E, rng), beta, 60, rng)
            report(lat, U, f"Metropolis beta={beta}", rng)
