import numpy as np

def sim_stiffness(N, beta, L, easy_plane=0.0, n_therm=500, n_meas=1500, seed=123):
    # 2D O(N) model with optional easy-plane penalty: -easy_plane * sum (n_z)^2 (for N=3)
    # Use Wolff single-cluster updates! Super fast, zero critical slowing down!
    rng = np.random.default_rng(seed)
    spins = np.zeros((L, L, N))
    spins[:, :, 0] = 1.0
    
    # For easy_plane > 0, use Metropolis/heatbath + Wolff in xy plane;
    # for isotropic (easy_plane == 0), pure Wolff is exact and super fast!
    idx = np.indices((L, L))
    even = (idx[0] + idx[1]) % 2 == 0
    odd = ~even

    def wolff_step(xy_only=False):
        if xy_only:
            r = rng.normal(size=2)
            r /= np.linalg.norm(r)
            r_full = np.array([r[0], r[1], 0.0])
        else:
            r_full = rng.normal(size=N)
            r_full /= np.linalg.norm(r_full)
        
        proj = np.tensordot(spins, r_full, axes=([2], [0]))
        x0, y0 = rng.integers(0, L, size=2)
        visited = np.zeros((L, L), dtype=bool)
        visited[x0, y0] = True
        stack = [(x0, y0)]
        cluster = [(x0, y0)]
        while stack:
            x, y = stack.pop()
            px = proj[x, y]
            for nx, ny in (((x+1)%L, y), ((x-1)%L, y), (x, (y+1)%L), (x, (y-1)%L)):
                if not visited[nx, ny]:
                    p_prod = px * proj[nx, ny]
                    if p_prod > 0:
                        if rng.random() < -np.expm1(-2.0 * beta * p_prod):
                            visited[nx, ny] = True
                            stack.append((nx, ny))
                            cluster.append((nx, ny))
        # Flip cluster
        xs = np.array([c[0] for c in cluster])
        ys = np.array([c[1] for c in cluster])
        spins[xs, ys] -= 2.0 * proj[xs, ys, None] * r_full[None, :]

    def metropolis_sweep():
        # Needed when easy_plane > 0 to equilibrate n_z
        for mask in (even, odd):
            h = (np.roll(spins, 1, axis=0) + np.roll(spins, -1, axis=0) +
                 np.roll(spins, 1, axis=1) + np.roll(spins, -1, axis=1))
            # propose small rotation
            prop = spins[mask] + 0.5 * rng.normal(size=(L*L//2, N))
            prop /= np.linalg.norm(prop, axis=1, keepdims=True)
            dE = (beta * np.sum((prop - spins[mask]) * h[mask], axis=1)
                  - easy_plane * (prop[:, 2]**2 - spins[mask][:, 2]**2))
            acc = np.log(rng.random(size=len(dE))) < dE
            cur = spins[mask]
            cur[acc] = prop[acc]
            spins[mask] = cur

    for _ in range(n_therm):
        if easy_plane == 0.0:
            for _ in range(3): wolff_step(False)
        else:
            wolff_step(True)
            metropolis_sweep()

    ups_list = []
    diamag_list = []
    J2_list = []
    J_self_list = []
    J_horiz_list = []
    J_vert_list = []
    J_diag_list = []

    half = L // 2
    for _ in range(n_meas):
        if easy_plane == 0.0:
            for _ in range(3): wolff_step(False)
        else:
            wolff_step(True)
            metropolis_sweep()

        sx = np.roll(spins, -1, axis=0)
        # Rotation in (0, 1) plane (around z-axis):
        # diamag = beta / L^2 * sum (n0 * n0' + n1 * n1')
        # J_x = n0 * n1' - n1 * n0'
        d_mat = spins[:, :, 0] * sx[:, :, 0] + spins[:, :, 1] * sx[:, :, 1]
        j_mat = spins[:, :, 0] * sx[:, :, 1] - spins[:, :, 1] * sx[:, :, 0]

        diamag = beta * d_mat.mean()
        J_tot = j_mat.sum()
        J2 = (beta**2 / (L**2)) * (J_tot**2)
        
        # 4 quadrants of size half x half
        q00 = j_mat[:half, :half].sum()
        q10 = j_mat[half:, :half].sum()
        q01 = j_mat[:half, half:].sum()
        q11 = j_mat[half:, half:].sum()
        
        scale = beta**2 / (L**2)
        J_self = scale * (q00**2 + q10**2 + q01**2 + q11**2)
        J_horiz = scale * 2.0 * (q00*q10 + q01*q11) # same y, shifted x
        J_vert  = scale * 2.0 * (q00*q01 + q10*q11) # same x, shifted y
        J_diag  = scale * 2.0 * (q00*q11 + q10*q01) # diagonal

        diamag_list.append(diamag)
        J2_list.append(J2)
        ups_list.append(diamag - J2)
        J_self_list.append(J_self)
        J_horiz_list.append(J_horiz)
        J_vert_list.append(J_vert)
        J_diag_list.append(J_diag)

    def m_e(arr):
        return np.mean(arr), np.std(arr) / np.sqrt(len(arr))

    return (m_e(ups_list), m_e(diamag_list), m_e(J2_list),
            m_e(J_self_list), m_e(J_horiz_list), m_e(J_vert_list), m_e(J_diag_list))

print(f"{'Model':<11} {'L':<3} {'Ups(L)':<15} {'Diamag':<8} {'J2_tot':<8} {'J_self':<8} {'J_horiz':<9} {'J_vert':<9} {'J_diag':<9}")
for name, N, beta, ep in [("2D O(2)", 2, 2.0, 0.0), ("2D O(3)", 3, 2.0, 0.0), ("2D O(3)EP", 3, 2.0, 1.0)]:
    for L in [4, 8, 16]:
        ups, dm, j2, js, jh, jv, jd = sim_stiffness(N, beta, L, easy_plane=ep, n_therm=400, n_meas=1200)
        print(f"{name:<11} {L:<3d} {ups[0]:.4f}+/-{ups[1]:.4f} {dm[0]:.4f}   {j2[0]:.4f}   {js[0]:.4f}   {jh[0]:+.4f}   {jv[0]:+.4f}   {jd[0]:+.4f}")