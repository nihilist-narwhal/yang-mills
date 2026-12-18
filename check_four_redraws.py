"""E38–E40. Polynomial identities, full finite-state forms and spectral weights."""
from fractions import Fraction as F
from math import log
import numpy as np
from numpy.polynomial import Polynomial
from scipy.linalg import eigh, eigvalsh, expm
from check_bridge_strip import strip


def algebra():
    u = Polynomial([F(0), F(1)])
    h2 = (1-2*u)**2
    h3 = (1-u)*(1-4*u)**2
    p4 = u+h2*(1-4*u)**2/12
    p5 = u+h2*h3/13
    assert list(p4.coef) == [F(1, 12), 0, F(13, 3), -8, F(16, 3)]
    assert p5.coef[1] == 0
    assert np.all((3*p4.deriv()-2*u*(32*u**2-36*u+13)).coef == 0)
    for k in (2, 8, 32, 128, 512):
        x = 1-F(1, k)
        w = 2*x*x/(1+x*x)
        t = x/(1+x)
        c1 = x*x/(1+x*x)
        assert w*t+(1-w)*t*t == c1
        for poly in (p4, p5):
            excess = w*poly(t)+(1-w)*poly(t*t)-c1
            assert 0 <= excess <= (1-x)**2
    print("Exact polynomial and Gaussian checks passed")


def fiber(p, a, nu):
    u = np.sqrt(nu)
    r = np.sqrt(p[a, :, None])*p/u[None, :]
    return u, r.T@r-np.outer(u, u)


def estimates(p, w, h=1.):
    q = p@p
    eye = np.eye(len(w))
    forms = np.zeros((5, len(w), len(w)))
    for a, nu in enumerate(q):
        u, m = fiber(p, a, nu)
        b = eye-np.outer(u, u)
        f = (b-2*m)@(b-4*m)
        m2 = m@m
        four = m+f@f/12
        five = m+f@(b-m)@f/13
        np.testing.assert_allclose(four, b/12+13*m2/3-8*m2@m+16*m2@m2/3,
                                   atol=2e-12)
        forms += w[a]*np.outer(u, u)*np.array([b, m, m2, four, five])
    d = np.diag(w)-q.T@(w[:, None]*q)
    np.testing.assert_allclose(forms[0], d, atol=1e-12)
    np.testing.assert_allclose(forms[1], p.T@(w[:, None]*p)-q.T@(w[:, None]*q),
                               atol=1e-12)
    a, b, c, d = [eigvalsh(z[1:, 1:], forms[0, 1:, 1:])[-1] for z in forms[1:]]
    t = np.array([np.sqrt(b), c, d, a])
    assert np.min(t) >= a-1e-9
    assert d <= a+4/13*(.25+b-a)+1e-9
    return np.maximum(0., .5*np.log((1-t)/t)/h)


def bottleneck(e, q):
    w = np.array([q, e, q])/(2*q+e)
    p0 = np.array([[1-e, e, 0], [q, 1-2*q, q], [0, e, 1-e]])
    p = (1-e*e)*p0+e*e*w
    assert p.min() > 0 and 1-e-2*q > 0
    f = np.array([-1., 0., 1.])
    atoms = []
    for a, nu in enumerate(p@p):
        u, m = fiber(p, a, nu)
        vals, vecs = eigh(m+2*np.outer(u, u))
        mass = w[a]*((u*(f-nu@f))@vecs)**2
        if a == 0:
            atoms += [(vals[i], 2*mass[i]) for i in (0, 1)]
        if a == 1:
            j = np.argmax(mass)
            atoms.append((vals[j], mass[j]))
    nodes, weights = np.array(atoms).T
    r = (1-e*e)*(1-e)
    np.testing.assert_allclose(weights.sum(), (1-r**4)*(w@(f*f)), atol=1e-14)
    weights /= weights.sum()
    np.testing.assert_allclose(weights@nodes, r*r/(1+r*r), atol=1e-11)
    z = (1-2*q+2*q*q)/(2-2*q)
    np.testing.assert_allclose(nodes, [0, z, 1/(2-2*q)], atol=5*e, rtol=0.)
    np.testing.assert_allclose(weights, [q**3/(1-2*q+2*q*q), 1/(4*z), (1-q)/2],
                               atol=5*e, rtol=0.)
    return p, w, nodes, weights


def circle(n, h):
    # Reversible grid diffusion on the circle with potential -2 cos(2x).
    dx = 2*np.pi/n
    v = -2*np.cos(2*dx*np.arange(n))
    w = np.exp(-v)
    w /= w.sum()
    gen = np.zeros((n, n))
    for offset in (1, -1):
        j = (np.arange(n)+offset) % n
        gen[np.arange(n), j] = np.exp(.5*(v-v[j]))/dx**2
    gen -= np.diag(gen.sum(axis=1))
    p = expm(h*gen)
    assert np.min(p) > 0
    # Orbits of x -> -x. Lump columns and choose one representative per row.
    mask = np.minimum(np.arange(n), n-np.arange(n))
    lump = np.eye(n//2+1)[mask]
    orbit = (p@lump)[:n//2+1]
    np.testing.assert_allclose(lump@orbit, p@lump, atol=1e-12)
    return estimates(orbit, w@lump, h)


if __name__ == '__main__':
    algebra()
    print("chain    original    four    five    direct")
    for el, mag in [(3.5, .01), (2.5, .1), (1.6, 1.6)]:
        p, w, levels = strip(6, el, mag)
        vals = estimates(p, w)
        np.testing.assert_allclose(vals[-1], -log(levels[-2]), atol=1e-10)
        print("strip", el, mag, vals)
    for q in (.1, .25, .4):
        p, w, nodes, weights = bottleneck(1e-6, q)
        vals = estimates(p, w)
        assert np.all(vals[:3] == 0) and vals[-1] > 0
        print("rare middle q", q, "nodes", nodes, "weights", weights)
    for n in (160, 320, 480):
        for h in (.0025, .00125, .000625):
            vals = circle(n, h)
            print("circle quotient", n, h, vals)
            assert vals[0] == 0.
            if n == 480 and h == .000625:
                assert vals[2] > .94*vals[-1] and vals[1] > .90*vals[-1]
