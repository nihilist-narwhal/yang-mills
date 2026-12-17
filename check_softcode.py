"""Finite commutator check and a radial Maxwell soft-pair form factor."""
import numpy as np
from scipy.special import roots_legendre


def commutators():
    rng = np.random.default_rng(419)
    n = 5
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    ops = (np.kron(a, np.eye(n)), np.kron(np.eye(n), a))
    A = rng.normal(size=(n*n, n*n))+1j*rng.normal(size=(n*n, n*n))
    for i, x in enumerate(ops):
        for j, y in enumerate(ops):
            def D(b):
                return x@b-b@x
            def B(b):
                return b@y.T-y.T@b
            lhs = (x@x@A@y.T@y.T)[0, 0]
            rhs = (i == j)*(2*A+4*B(D(A)))+B(B(D(D(A))))
            assert abs(lhs-rhs[0, 0]) < 1e-12
    print('paired photon diagonal and cross commutator identities passed')


def nodes(n, lo, hi):
    t, w = roots_legendre(n)
    return lo+(hi-lo)*(t+1)/2, (hi-lo)*w/2


def radial(n):
    # f=i P_T e_1 b(|p|) normalized. Test electric bump has integral one
    # at R=1. Unitary Fourier transform, w=i sqrt(|k|/2) P_T e_1 ghat(k).
    p, dp = nodes(n, 1., 2.)
    b = np.exp(-1/(1-(2*p-3)**2))
    ang = 8*np.pi/3
    b /= np.sqrt(ang*(dp@(p*p*b*b)))
    r, dr = nodes(n, 0., 1.)
    wt = dr*r*r*np.exp(-1/(1-r*r))
    wt /= wt.sum()
    def scaled(h):
        ghat = np.sinc(np.outer(h*p, r)/np.pi)@wt/(2*np.pi)**1.5
        return ang*(dp@(p*p*b*np.sqrt(p/2)*ghat))
    # Strip off the h-independent vacuum Weyl factor exp(-||w||^2/2).
    hs = 2.**(-np.arange(2, 9))
    values = np.array([h**4*scaled(h)**2/np.sqrt(6) for h in hs])
    assert abs(np.log2(values[-2]/values[-1])-4) < 1e-4
    return values


if __name__ == '__main__':
    commutators()
    a, b = radial(96), radial(160)
    assert np.max(abs(a/b-1)) < 1e-10
    print('quarter-to-1/256 detector amplitude ratios per halving', a[:-1]/a[1:])
