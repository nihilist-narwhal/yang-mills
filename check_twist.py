"""Finite checks of the Wilson Hessian and pin formula in twist.md."""
from itertools import combinations
import numpy as np

AXES = range(4)
PAIRS = list(combinations(AXES, 2))


def prod(q, p):
    a, b = q[..., :1], p[..., :1]
    v, w = q[..., 1:], p[..., 1:]
    return np.concatenate([a*b-dot(v, w)[..., None], a*w+b*v+np.cross(v, w)], -1)


def dot(x, y):
    return (x*y).sum(-1)


def inv(q):
    return q*np.array([1, -1, -1, -1])


def rotate(q, v):
    return v+2*np.cross(q[..., 1:], q[..., :1]*v+np.cross(q[..., 1:], v))


def shift(x, i):
    return np.roll(x, -1, axis=i)


def vary(U, g, t):
    r = t*np.linalg.norm(g, axis=-1, keepdims=True)
    return prod(np.concatenate([np.cos(r), t*np.sinc(r/np.pi)*g], -1), U)


def plaq(u, v, i, j):
    return prod(prod(u, shift(v, i)), inv(prod(v, shift(u, j))))


def second(U, g):
    # 5-point second difference on the product geodesic, beta = 1.
    def action(t):
        V = vary(U, g, t)
        return sum((1-plaq(V[i], V[j], i, j)[..., 0]).sum() for i, j in PAIRS)
    h = .003
    return (-action(2*h)+16*action(h)-30*action(0)+16*action(-h)-action(-2*h))/(12*h*h)


def decompose(U, g):
    # Time coordinate 0, spatial pin at time zero.
    assert np.all(g[1:, 0] == 0)
    T = lambda i, v: rotate(U[i], shift(v, i))
    A = lambda i, v: np.roll(rotate(inv(U[i]), v), 1, axis=i)
    div = sum(g[i]-A(i, g[i]) for i in AXES)
    rough = sum(dot(T(i, g[j])-g[j], T(i, g[j])-g[j]).sum()
                for i in AXES for j in AXES)
    rough -= dot(div[0], div[0]).sum()
    curl, residual, comm = 0., 0., 0.
    for i, j in PAIRS:
        a, b, c, d = g[i], T(i, g[j]), T(j, g[i]), g[j]
        q = plaq(U[i], U[j], i, j)
        k = a+b-c-d
        spin = np.cross(a, b)+np.cross(c, d)-np.cross(c+d, a+b)
        curl += dot(k, k).sum()
        residual += ((q[..., 0]-1)*dot(k, k)+2*dot(q[..., 1:], spin)).sum()
        term = 2*dot(c, rotate(inv(q), b)-b).sum()
        alt = 2*dot(g[i], T(i, A(j, g[j]))-A(j, T(i, g[j]))).sum()
        np.testing.assert_allclose(term, alt, atol=1e-9)
        comm += term
    penalty = dot(div[1:], div[1:]).sum()
    np.testing.assert_allclose(curl+penalty, rough+comm, atol=1e-9)
    return rough, residual+comm, penalty  # check sign via numerical action


def test_random():
    rng = np.random.default_rng(2201)
    err = []
    for eps in (.03, .2, 1., 4.):
        z = rng.normal(size=(4, 5, 4, 4, 4, 4))
        z[..., 0] += 1/eps
        U = z/np.linalg.norm(z, axis=-1, keepdims=True)
        g = rng.normal(size=z.shape[:-1]+(3,))
        g[1:, 0] = 0
        D, K, penalty = decompose(U, g)
        h = second(U, g)
        err.append(abs(h-(D+K-penalty))/D)
    print('largest Hessian error / roughness', max(err))
    assert max(err) < 3.e-8


def test_pair():
    rng = np.random.default_rng(776)
    q = rng.normal(size=(2, 2000, 4))
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    v, w = q[..., 1:]
    n2 = dot(np.cross(v, w), np.cross(v, w))
    r2 = n2/np.maximum(dot(v, v), dot(w, w))
    K = 4*((dot(v, v)+dot(w, w))[:, None, None]*np.eye(3)
           -v[..., None]*v[:, None, :]-w[..., None]*w[:, None, :])
    ratio = np.linalg.eigvalsh(K)[:, 0]/r2
    assert ratio.min() >= 2-1.e-10
    print('smallest two-loop ratio', ratio.min())


def rectangle_difference(U, f):
    u, v = U[1], U[2]
    uu, vv = prod(u, shift(u, 1)), prod(v, shift(v, 2))
    p = prod(prod(uu, shift(shift(v, 1), 1)), inv(prod(v, shift(uu, 2))))
    q = prod(prod(u, shift(vv, 1)), inv(prod(vv, shift(shift(u, 2), 2))))
    return np.sum(f[:, None, None, None]*(q[..., 0]-p[..., 0]))


def test_background():
    N = 24
    f = np.sin(np.pi*np.arange(N)/N)
    for theta in (.03, .1, .25):
        U = np.zeros((4, N, 4, 4, 4, 4))
        U[..., 0] = 1.
        g = np.zeros(U.shape[:-1]+(3,))
        for i in (1, 2):
            U[i, ..., 0] = np.cos(theta)
            U[i, ..., i] = np.sin(theta)
            g[i, ..., i-1] = (3-2*i)*f[:, None, None, None]
        D, K, penalty = decompose(U, g)
        norm = (g*g).sum()
        variation = np.random.default_rng(710).normal(size=g.shape)
        variation[1:, 0] = 0
        h = 1.e-4
        def value(t):
            return rectangle_difference(vary(U, variation, t), f)
        derivative = (-value(2*h)+8*value(h)-8*value(-h)+value(-2*h))/(12*h)
        ref = -16*np.sin(theta)**5*np.cos(theta)*np.sum(g*variation)
        np.testing.assert_allclose(derivative, ref, atol=1.e-9)
        cost = 4*np.sin(np.pi/(2*N))**2
        expected = 4*np.sin(theta)**2
        np.testing.assert_allclose([D/norm, K/norm, penalty],
                                   [cost+expected, -2*expected, 0.], atol=1.e-10)
        h = second(U, g)/norm
        np.testing.assert_allclose(h, cost-expected, atol=2.e-9)
        print(f'theta {theta:.2f}   D {D/norm:.8f}   K {K/norm:.8f}   Hessian {h:.8f}')


if __name__ == '__main__':
    test_pair()
    test_random()
    test_background()
