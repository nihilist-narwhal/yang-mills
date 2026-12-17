"""Finite quotient-channel test with a reference qubit. No Yang-Mills estimate."""
import numpy as np


def distance(A, B):
    return np.abs(np.linalg.eigvalsh(A-B)).sum()/2


def example():
    # Eight characters over a cyclic base of length n. Use character coordinates.
    # A random translation combines a cyclic shift with a uniform flux twist.
    # Prepare reference-entangled waves in three Fourier modes of that base.
    n, q, ref = 32, 8, 2
    x = np.arange(n)
    wave = np.exp(2j*np.pi*np.outer([-1, 0, 1], x)/n)/np.sqrt(n)
    rng = np.random.default_rng(42)
    c = rng.normal(size=(q, 3, ref))+1j*rng.normal(size=(q, 3, ref))
    c /= np.linalg.norm(c)
    psi = np.einsum('qar,ax->qxr', c, wave)
    chi = (-1.)**np.array([[(a & b).bit_count() for a in range(q)] for b in range(q)])
    samples = np.stack([np.roll(psi, k, axis=1)*sign[:, None, None]
                        for k in range(n) for sign in chi]).reshape(q*n, -1)
    rho = (samples.T@samples.conj())/(q*n)
    ref_blocks = np.einsum('qxr,qxs->qrs', psi, psi.conj())
    previous = 1.
    for width in (16, 8, 4, 2, 1):
        cell = x//width
        same = (cell[:, None] == cell[None, :])
        layout = np.tile(np.repeat(cell, ref), q)
        out = rho*(layout[:, None] == layout[None, :])
        target = np.zeros_like(out)
        P = np.kron(np.eye(q), np.kron(same/width, np.eye(ref)))
        for a, R in enumerate(ref_blocks):
            idx = slice(a*n*ref, (a+1)*n*ref)
            target[idx, idx] = np.kron(same/n, R)
        # Trace within each cell over the quotient coordinate, retaining
        # character coherence in principle. Check the measure/prepare identity.
        shaped = out.reshape(q, n, ref, q, n, ref)
        compressed = np.zeros_like(shaped)
        for j in range(n//width):
            idx = np.flatnonzero(cell == j)
            tr = sum(shaped[:, v, :, :, v, :] for v in idx)
            for v in idx:
                for w in idx:
                    compressed[:, v, :, :, w, :] = tr/width
        assert np.linalg.norm(compressed.reshape(out.shape)-target) < 1e-13
        eta = max(0., 1-np.vdot(P, out).real)
        d = distance(out, target)
        assert 2*d <= 2*np.sqrt(eta)+eta+1e-12 and d <= previous+1e-12
        assert np.linalg.eigvalsh(target-P@out@P)[0] > -1e-12
        print(f'width {width:2}, projection loss {eta:.7f}, trace distance {d:.7f}')
        previous = d
    assert previous < 1e-12


if __name__ == '__main__':
    example()
