"""Finite Gaussian and linearized Wilson checks for anchor.md."""
from itertools import combinations
from math import acosh, pi, sin, sinh, sqrt
import numpy as np
from scipy.fft import dst


def chain(n, mass2):
    lap = (2+mass2)*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    return np.linalg.inv(lap)


def regression(C, target, i):
    a = np.zeros(len(C))
    a[:i] = np.linalg.solve(C[:i, :i], (C@target)[:i])
    np.testing.assert_allclose(a@C@a, a@C@target, atol=1.e-10)
    return a@C@a, a@C@a[::-1]


def scalar(n):
    # Massless normalized box sum, before the common volume normalization.
    lam, wt = np.array([0.]), np.array([1.])
    i = 7*n//16
    for _ in range(3):
        idx = np.arange(1, n+1, 2)
        vals = 4*np.sin(pi*idx/(2*(n+1)))**2
        weights = dst(np.ones(n), type=1, norm='ortho')[::2]**2
        lam = np.add.outer(lam, vals).ravel()
        wt = np.multiply.outer(wt, weights).ravel()
    k = 2*np.arcsinh(np.sqrt(lam)/2)

    def side(l):
        return np.exp(-k)*np.expm1(-l*k)/np.expm1(-k)/(1+np.exp(-(l+1)*k))

    def var(l):
        return (l-2*side(l))/lam

    d = 1+side(i-1)+side(n-i)
    cov = np.exp((2*i-n-1)*k)*np.expm1(-2*i*k)**2/(2*np.sinh(k)*(-np.expm1(-2*(n+1)*k)))
    v, c = var(n)-var(n-i), d*d*cov
    # Independently check with dense covariance regression.
    for j in np.linspace(0, len(lam)-1, 11, dtype=int):
        direct = regression(chain(n, lam[j]), np.ones(n), i)
        np.testing.assert_allclose([v[j], c[j]], direct, atol=1.e-11, rtol=1.e-9)
    r = (wt@c)/(wt@v)
    assert r**2 < 5/32 < r
    print(f'scalar n={n} isolated {r*r:.6f} shared {r:.6f}')


def geometry(n):
    # Full box with frozen tangential boundary. Normal edges at 0 and n are free.
    # One real color. Check d* d on the separated mode by the full curl bilinear form.
    N = n+1
    rng = np.random.default_rng(131)
    A = rng.normal(size=(4,)+(N+1,)*4)
    for i in range(4):
        for j in range(4):
            if j == i:
                A[i].swapaxes(j, 0)[N] = 0
            else:
                A[i].swapaxes(j, 0)[[0, N]] = 0
    phi = np.sin(2*pi*np.arange(N+1)/N)*sqrt(2/N)
    phi[[0, N]] = 0.
    profile = np.outer(phi, phi)/sqrt(N)
    mode = rng.normal(size=n)
    V = np.zeros_like(A)
    V[1, 1:N, :N] = mode[:, None, None, None]*profile
    # Differences along the time axis and second and third spatial axes.
    lhs = 0.
    for i, j in combinations(range(4), 2):
        def curl(g):
            return (np.diff(g[j], axis=i).swapaxes(j, 0)[:N].swapaxes(j, 0)
                    -np.diff(g[i], axis=j).swapaxes(i, 0)[:N].swapaxes(i, 0))
        lhs += np.sum(curl(A)*curl(V))
    X = np.sum(A[1, 1:N, :N]*profile, axis=(1, 2, 3))
    rhs = np.diff(np.pad(mode, 1))@np.diff(np.pad(X, 1))+8*sin(pi/N)**2*(mode@X)
    np.testing.assert_allclose(lhs, rhs, atol=1.e-10)
    print(f'full curl bilinear form n={n} error {abs(lhs-rhs):.3g}')


def wilson(n):
    mass2 = 8*sin(pi/(n+1))**2
    C = chain(n, mass2)
    i = 7*n//16
    target = np.zeros(n)
    target[n//2-1:n//2+1] = .5
    v, c = regression(C, target, i)
    k = acosh(1+mass2/2)
    rho = sinh(k*i)/sinh(k*(n+1-i))
    np.testing.assert_allclose(c/v, rho)
    # Gaussian quadrature of the two scalar conditional expectations in one color.
    z, w = np.polynomial.hermite_e.hermegauss(5)
    weight = np.outer(w, w)/(2*pi)
    X = sqrt(v)*z[:, None]
    Y = sqrt(v)*(rho*z[:, None]+sqrt(1-rho**2)*z[None, :])
    for h2 in (0, 3*v):
        def pair(a):
            return (X*X-v+2*a*X)*(Y*Y-v+2*a*Y)
        num = np.sum(weight*(pair(sqrt(h2))+2*pair(0)))
        r = (3*v*rho**2+2*h2*rho)/(3*v+2*h2)
        np.testing.assert_allclose(num/(6*v*v+4*h2*v), r)
    assert rho**2 < 5/32 < r
    print(f'Wilson limit n={n} v={v:.6f} isolated {rho**2:.6f} anchored {r:.6f} linear {rho:.6f}')


if __name__ == '__main__':
    geometry(16)
    for side in (32, 64, 128):
        scalar(side)
        wilson(side)
