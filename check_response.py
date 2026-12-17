"""Dynamic Wilson background Hessian. Frequencies and angles are in radians."""
from itertools import combinations
import numpy as np
from check_twist import second


def direct(p, b, charged=True):
    """Build all six plaquette quadratic forms before cancellations, plus gauge fixing."""
    n = len(b)
    eye = np.eye(4*n).reshape(4, n, 4*n)
    axis = np.exp(1j*np.array(p)[:, None])*np.ones((3, n))
    if charged:
        axis[0] *= np.exp(1j*b)
    def forward(i, X):
        return np.roll(X, -1, axis=0) if i == 0 else axis[i-1, :, None]*X
    div = np.roll(eye[0], 1, axis=0).astype(complex)-eye[0]
    for i in range(1, 4):
        div += (axis[i-1, :, None].conj()-1)*eye[i]
    M = div.conj().T@div
    for i, j in combinations(range(4), 2):
        delta = np.roll(b, -1)-b if (i, j) == (0, 1) else np.zeros(n)
        phase = np.exp(1j*delta[:, None]) if charged else 1.
        rows = [eye[i], forward(i, eye[j]), -phase*forward(j, eye[i]), -phase*eye[j]]
        curl = sum(rows)
        M += curl.conj().T@(np.cos(delta[:, None]/2)*curl)
        if charged:
            for X, Y in combinations(rows, 2):
                term = X.conj().T@(-1j*np.sin(delta[:, None]/2)*Y)
                M += term+term.conj().T
    spatial = np.sum(abs(axis-1)**2, axis=0)
    ghost = np.diag(2+spatial)-np.roll(np.eye(n), 1, axis=0)-np.roll(np.eye(n), -1, axis=0)
    return M, ghost, div


def quaternion_test():
    # Independent 4D Wilson action differences, testing both charges at once.
    rng = np.random.default_rng(2011)
    n, L = 6, 3
    b = rng.normal(size=n)
    shape = (4, n, L, L, L)
    U = np.zeros(shape+(4,))
    U[..., 0] = 1.
    U[1, ..., 0] = np.cos(b[:, None, None, None]/2)
    U[1, ..., 3] = np.sin(b[:, None, None, None]/2)
    g = rng.normal(size=shape+(3,))
    g /= np.linalg.norm(g)
    answer = 0.
    for charged, h in [(True, g[..., 0]+1j*g[..., 1]), (False, g[..., 2])]:
        modes = np.fft.fftn(h, axes=(2, 3, 4), norm='ortho')
        for k in np.ndindex(L, L, L):
            M, _, div = direct(2*np.pi*np.array(k)/L, b, charged)
            v = modes[(slice(None), slice(None))+k].ravel()
            answer += np.vdot(v, M@v).real-np.linalg.norm(div@v)**2
    err = abs(answer-second(U, g))
    print('Wilson action second difference error', err)
    assert err < 2e-7


def determinant(p, b):
    M, K, _ = direct(p, b)
    N, _, _ = direct(p, b, False)
    def logdet(X):
        return 2*np.log(np.linalg.cholesky(X).diagonal().real).sum()
    return (logdet(M)-2*logdet(K)+.5*logdet(N))/len(b)


def finite_formula(p, n, j):
    parts = 4*np.sin(np.array(p)/2)**2
    d, u = sum(parts), parts[0]
    s = 4*np.sin(np.pi*j/n)**2
    t = 2*np.pi*np.arange(n)/n
    G = 1/(d+4*np.sin(t/2)**2)
    g = G.mean()
    I, I0 = np.mean(G*np.roll(G, j)), np.mean(G**2)
    return (np.sin(p[0])**2*(4*(I0-I)/s+.5*I)
            -(1-u/4)*(4+d)*I+np.cos(p[0])*g/4-(1+(u-d)*g)/16)


def determinant_test():
    n = 10
    err = 0.
    for p in [(0.34, .13, .21), (1.5, -.5, 2.), (np.pi, 0., 0.), (0., .8, .3)]:
        for j in (1, 3, 5):
            z = np.cos(2*np.pi*j*np.arange(n)/n)
            z /= np.sqrt(np.mean(z*z))
            def diff(x):
                return determinant(p, x*z)-determinant(p, x*np.ones(n))
            h = .0015
            val = (16*(diff(h)+diff(-h))-(diff(2*h)+diff(-2*h)))/(24*h*h)
            val /= 4*np.sin(np.pi*j/n)**2
            err = max(err, abs(val-finite_formula(p, n, j)))
    print('finite determinant curvature max error', err)
    assert err < 1e-6


def responses(d, u, s):
    """Full and two-scalar response. d = spatial eigenvalue, u = 1-axis part."""
    a = d*(4+d)
    g = 1/np.sqrt(a)
    I = (2+d)*g/(a+s)
    scalar = 4*u*(1-u/4)*I/a
    full = (scalar+(1-u/4)*(.5*u-4-d)*I+(1-u/2)*g/4
            -(1+(u-d)*g)/16)
    return full, scalar


def average(L, freq):
    p = 2*np.pi*np.arange(L)/L
    v = 4*np.sin(p/2)**2
    plane = v[:, None]+v[None, :]
    result = np.zeros(2)
    for i, u in enumerate(v):
        d = (plane+u).ravel()
        if i == 0:
            d = d[1:]
        full, scalar = responses(d, u, 4*np.sin(freq/2)**2)
        assert full.max() < 0 and scalar.min() >= 0
        result += np.array([full.sum(), scalar.sum()])
    return result/L**3


if __name__ == '__main__':
    quaternion_test()
    determinant_test()
    for p in [(.5, -.05, .2), (np.pi, np.pi, 0.), (0., .1, -.4)]:
        v = 4*np.sin(np.array(p)/2)**2
        for s in (0.1, 1., 4.):
            j = round(4096*np.arcsin(np.sqrt(s)/2)/np.pi)
            expected = responses(v.sum(), v[0], 4*np.sin(np.pi*j/4096)**2)[0]
            assert abs(finite_formula(p, 4096, j)-expected) < 1e-10
    print('L   full(0)   scalar(0)  full(2pi/L)   full(pi/2)   change/log 2')
    prev = None
    for L in (4, 8, 16, 32, 64, 128):
        w = average(L, 0.)
        print(f'{L:3}  {w[0]:.7f} {w[1]:.7f}  {average(L, 2*np.pi/L)[0]:.7f}'
              f'     {average(L, np.pi/2)[0]:.7f}', (w-prev)/np.log(2) if prev is not None else '')
        prev = w
    print('log slopes', np.array([-11, 1])/(24*np.pi**2))
