"""E34-E36. Finite differences, twisted modes, regular pi flux and Green sum.
Numerical diagnostics except for the return probability bound.
"""
from fractions import Fraction
from math import comb, pi
from itertools import combinations
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.linalg import expm

rng = np.random.default_rng(340036)


def skew(n):
    z = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    a = (z-z.conj().T)/2
    return (a-np.eye(n)*np.trace(a)/n)/np.sqrt(n)


def prod(mats):
    a = np.eye(mats.shape[-1], dtype=complex)
    for m in mats:
        a = a@m
    return a


def face(g, x):
    # Direct derivative of -Re tr product, without transporting increments.
    a = np.eye(g.shape[-1], dtype=complex)
    b = np.zeros_like(a)
    c = b.copy()
    for u, v in zip(g, x):
        a, b, c = a@u, b@u+a@u@v, c@u+2*b@u@v+a@u@v@v
    val = -np.trace(c).real
    corners = x+np.roll(g@x@g.conj().transpose(0, 2, 1), -1, axis=0)
    bound = np.vdot(corners, corners).real
    assert abs(val) <= bound+1e-10
    return val, bound


def faces():
    worst = 0.
    for n in (2, 3, 4, 7):
        for _ in range(25):
            g = np.array([expm(skew(n)) for i in range(4)])
            x = np.array([skew(n) for i in range(4)])
            def f(t):
                return -np.trace(prod(g@np.array([expm(t*v) for v in x]))).real
            h = .001
            val, bound = face(g, x)
            d2 = (-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))/(12*h*h)
            worst = max(worst, abs(val-d2))
            assert bound > 0
        unit = np.tile(np.eye(n), (4, 1, 1))
        x = np.zeros_like(unit)
        x[:, 0, 1], x[:, 1, 0] = 1., -1.
        for sign in (1, -1):
            unit[0, :2, :2] = np.eye(2)*sign
            val, bound = face(unit, x)
            close(val, sign*bound)
    assert worst < 2e-7
    print('100 direct face derivatives, max absolute FD error', worst)
    # Exact sign witness in the T_a=-i sigma_a/2 convention.
    t = -.5j*np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    u = np.tile(np.eye(2, dtype=complex), (4, 1, 1))
    u[0] = 2*t[2]
    close(face(u, np.array([t[0], t[1], t[0]*0, t[0]*0]))[0]/2, .5)
    for theta in np.linspace(-pi, pi, 701):
        d = np.roll(np.eye(4), -1, axis=0).astype(complex)
        d[-1, 0] = np.exp(2j*theta)
        c = np.cos(theta)*np.eye(4)+np.exp(-1j*theta)*(d+d@d+d@d@d)
        b = 2*np.eye(4)+d+d.conj().T
        close(c, c.conj().T, atol=1e-13)
        for sign in (1, -1):
            assert np.linalg.eigvalsh(b+sign*c).min() > -1e-12
    print('Twist and commutator sign passed')


def constants():
    # Check the adjoint Casimir via an explicit orthonormal real su(N) basis.
    for n in (2, 3, 5):
        gen = []
        for i, j in combinations(range(n), 2):
            e = np.zeros((n, n))
            e[i, j] = 1
            gen.extend([.5*(e-e.T), .5j*(e+e.T)])
        for i in range(1, n):
            gen.append(1j*np.diag([1]*i+[-i]+[0]*(n-1-i))/np.sqrt(2*i*(i+1)))
        gen = np.array(gen)
        close(2*np.einsum('aij,bij->ab', gen.conj(), gen).real, np.eye(n*n-1), atol=1e-13)
        a = skew(n)
        adj = a@gen-gen@a
        close(np.vdot(adj, adj), n*np.vdot(a, a))
        # At trivial links the pair differential adds the two spatial
        # velocities and the difference of two temporal ones. Staggering
        # in space reaches the squared operator norm used in E35.
        for d in (3, 4):
            sp = np.ones(d-1)
            tm = d-1
            out = 2*sp+2*tm
            close(out@out/(2*n*(sp@sp+tm**2)), 2*d/n)
    print('Casimir and stacked gradient constants passed')


def flux(L):
    # Build the actual links as quaternions. The color k line picks up
    # minus signs across seams 2 and 3. Check curl by path differences.
    shape = (L, L, L)
    x = np.indices(shape)
    seams = (x[1] == L-1, x[2] == L-1)
    signs = (-1.)**np.array([0*x[0], x[0], x[0]+x[1]])
    u = np.zeros((3, *shape, 4))
    u[..., 0] = signs
    for i in (1, 2):
        u[i, ..., i] = signs[i]*seams[i-1]
        u[i, ..., 0] *= ~seams[i-1]

    def mul(a, b):
        a0, av = a[..., :1], a[..., 1:]
        b0, bv = b[..., :1], b[..., 1:]
        return np.concatenate([a0*b0-(av*bv).sum(axis=-1, keepdims=True),
                               a0*bv+b0*av+np.cross(av, bv)], axis=-1)

    def diff(f, i, adj=False):
        sign = 1 if i == 0 else 1-2*seams[i-1]
        return (np.roll(sign*f, 1, axis=i) if adj else sign*np.roll(f, -1, axis=i))-f

    h = (-1.)**x.sum(axis=0)*np.sin(pi*(x[1]+1)/L)*np.sin(pi*(x[2]+1)/L)
    z = np.array([0*h, diff(h, 2, True), -diff(h, 1, True)])
    z /= np.linalg.norm(z)
    close(sum(diff(z[i], i, True) for i in range(3)), 0., atol=1e-13)
    def action(t):
        e = np.zeros_like(u)
        e[..., 0] = np.cos(t*z/2)
        e[..., 3] = np.sin(t*z/2)
        g = mul(e, u)
        result = 0.
        for i, j in combinations(range(3), 2):
            a = mul(g[i], np.roll(g[j], -1, axis=i))
            b = mul(g[j], np.roll(g[i], -1, axis=j))
            # Stable difference from the t=0 central value.
            sign = -np.ones(shape)
            if (i, j) == (1, 2):
                sign[seams[0] & seams[1]] = 1.
            if t == 0:
                close((a*b).sum(axis=-1), sign)
            result += .5*np.sum(sign[..., None]*(a-sign[..., None]*b)**2)
        return result
    step = 1e-4
    val = (action(step)+action(-step)-2*action(0))/step**2
    close(val, -1-2*np.cos(pi/(2*L))**2, atol=1e-8)
    # Finite Fourier upper bound on Ric_inf along Z.
    upper = .5
    for twist in ([0, 0, .5], [0, .5, 0]):
        p = 2*pi*(x+np.array(twist)[:, None, None, None])/L
        lap = (2-2*np.cos(p)).sum(axis=0)
        for i in range(3):
            upper += np.sum(z[i]**2)*np.mean((1+np.cos(p[i]))/lap)
    print(f'L={L:2}  H={val:.8f}  Ric upper={upper:.8f}  upper at beta=1: {upper+val+.5:.8f}')
    assert upper+val+.5 < 0


def green():
    v = sum(Fraction(comb(2*n, n)*sum(comb(n, j)**2*comb(2*j, j)
                                     for j in range(n+1)), 36**n) for n in range(65))
    assert v < Fraction(146, 100)
    assert Fraction(1, 4)*(Fraction(3*22, 16*7))**3 < Fraction(23, 100)**2
    assert Fraction(1, 6)+4*Fraction(169, 600) < Fraction(13, 10)
    print('Return sum through 64', float(v), 'and rational tail check passed')


if __name__ == '__main__':
    faces()
    constants()
    green()
    for size in (4, 6, 10, 16, 32):
        flux(size)
