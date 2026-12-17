"""Two spatial SU(2) loops, one site. Independent check by harmonic truncation."""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import eval_gegenbauer, eval_legendre, ive, roots_legendre


def model(beta, cutoff, points, interacting=True, inspect=None, observe=None, partner=False):
    # q = (cos(theta), sin(theta) * axis). Midpoint nodes on (0, pi/2).
    # p even folds both center signs. Simultaneous conjugation leaves z=axis1.axis2.
    theta = (np.arange(points)+.5)*np.pi/(2*points)
    c, s = np.cos(theta), np.sin(theta)
    z, w = roots_legendre(points)
    weight = np.outer(s**2, s**2)
    damping = np.exp(-2*beta*weight[:, :, None]*(1-z**2)) if interacting else 1.
    blocks, cursor = [], 0
    angular = []
    for ell in range(cutoff+1):
        p = np.arange(ell+ell%2, cutoff+1, 2)
        R = (s[:, None]**(ell+1) *
             eval_gegenbauer(p-ell, ell+1, c[:, None]))
        R /= np.linalg.norm(R, axis=0)
        assert np.max(abs(R.T@R-np.eye(len(p)))) < 1e-10
        angular.append(np.sqrt((2*ell+1)*w/2)*eval_legendre(ell, z))
        k = ive(p+1, beta)/ive(1, beta)
        blocks.append((slice(cursor, cursor+len(p)**2), R, np.sqrt(np.outer(k, k))))
        cursor += len(p)**2
    Z = np.array(angular)
    assert np.max(abs(Z@Z.T-np.eye(cutoff+1))) < 1e-10

    def synthesize(x):
        grid = np.empty((len(blocks), points*points))
        for j, (sl, R, root) in enumerate(blocks):
            grid[j] = (R@(root*x[sl].reshape(root.shape))@R.T).ravel()
        return (grid.T@Z).reshape(points, points, points)

    def transfer(x, obs=1.):
        field = synthesize(x)*damping*obs
        grid = Z@field.reshape(-1, points).T
        result = np.empty_like(x)
        for j, (sl, R, root) in enumerate(blocks):
            result[sl] = (root*(R.T@grid[j].reshape(points, points)@R)).ravel()
        return result

    # sqrt(K) exp(-beta V) sqrt(K) shares its positive spectrum with T.
    op = LinearOperator((cursor, cursor), matvec=transfer, dtype=float)
    start = np.random.default_rng(31).standard_normal(cursor)
    values, vectors = eigsh(op, k=2, which='LA', tol=1e-10, v0=start)
    for val, vec in zip(values, vectors.T):
        assert np.linalg.norm(transfer(vec)-val*vec) < 1e-8
    # Lag-m autocorrelation of |Im q_1|^2 under the ground state chain.
    top = values[1]
    a = s[:, None, None]**2
    u = vectors[:, 1]
    mean = u@transfer(u, a)/top
    var = u@transfer(u, (a-mean)**2)/top
    v = transfer(u, a-mean)/top
    v0 = v.copy()
    lag = round(beta**(1/3))
    for _ in range(lag-1):
        v = transfer(v)/top
    autocorr = v0@v/var
    gap = -np.log(values[0]/top)
    assert 0 < autocorr <= np.exp(-gap*lag)+1e-9
    if inspect is not None:
        inspect(transfer, top, u, vectors[:, 0], v0, var, gap)
    if observe is not None:
        # Map a harmonic eigenvector into the weighted slice quadrature.
        def slice_vector(x):
            return synthesize(x)*np.sqrt(damping/top)
        odd = None
        if partner:
            # Inversion of one loop acts on angular degree ell by (-1)^ell.
            indices = np.concatenate([np.arange(sl.start, sl.stop)
                                      for sl, _, _ in blocks[1::2]])
            def embed(x):
                full = np.zeros(cursor)
                full[indices] = x
                return full
            odd_op = LinearOperator((len(indices),)*2,
                                    matvec=lambda x: transfer(embed(x))[indices], dtype=float)
            ov, oe = eigsh(odd_op, k=1, which='LA', tol=1e-11, v0=start[indices])
            vec = embed(oe[:, 0])
            assert np.linalg.norm(transfer(vec)-ov[0]*vec) < 1e-8
            ogap = -np.log(ov[0]/top)
            odd = (slice_vector(vec)*np.exp(ogap/2), ogap, z)
        observe(slice_vector(u), slice_vector(v), slice_vector(vectors[:, 0])*np.exp(gap/2),
                a-mean, gap, var, autocorr, lag, odd)
    return gap, -np.log(top), autocorr


def free_gap(beta):
    return -np.log(ive(3, beta)/ive(1, beta))


if __name__ == '__main__':
    for beta in (4, 16, 64):
        gap, energy, corr = model(beta, 12, 24, False)
        assert abs(energy) < 1e-11 and abs(gap-free_gap(beta)) < 1e-10
        assert abs(corr-np.exp(-round(beta**(1/3))*gap)) < 1e-10
    print('beta cutoff grid free gap  coupled gap scaled gap scaled E0 lag free corr size corr')
    for beta, cuts in [(4, (8, 10)), (16, (16, 20)), (64, (32, 40)),
                       (256, (56, 72)), (1024, (80, 96))]:
        lag = round(beta**(1/3))
        free_corr = np.exp(-lag*free_gap(beta))
        runs = []
        for cutoff in cuts:
            size = cutoff+(12 if beta <= 64 else 24)
            gap, energy, corr = model(beta, cutoff, size)
            runs.append([gap, energy, corr])
            print(f'{beta:4} {cutoff:5} {size:4} {free_gap(beta):9.6f} {gap:10.6f} '
                  f'{beta**(1/3)*gap:10.6f} {beta**(1/3)*energy:9.6f} '
                  f'{lag:3} {free_corr:9.6f} {corr:9.6f}', flush=True)
        assert np.max(np.abs(np.diff(runs, axis=0))) < 1e-4
