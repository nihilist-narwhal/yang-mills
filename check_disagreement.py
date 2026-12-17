"""Check the slab covariance and singlet discriminator in disagreement.md."""
from math import pi
import numpy as np
from scipy.special import roots_legendre


def slab(h, order):
    # Gauss quadrature in the three tangential frequencies. Average both
    # normal slabs explicitly via the geometric series.
    x, w = roots_legendre(order)
    t = pi*(1+x)/2
    lam = 4*np.sin(t/2)**2
    # Squared Fourier transform of a normalized interval of h sites.
    wt = w/2*(np.sin(h*t/2)/np.sin(t/2))**2/h
    a = np.add.outer(lam, lam)
    aw = np.multiply.outer(wt, wt)
    val = 0.
    for u, wp in zip(lam, wt):
        k = 2*np.arcsinh(np.sqrt(a+u)/2)
        normal = (np.exp(-(2*h+1)*k)*(np.expm1(-h*k)/np.expm1(-k))**2/h)
        val += wp*np.sum(aw*a*normal/(2*np.sinh(k)))
    return val


def explicit(h):
    # Finite periodic approximation, full four-dimensional symbol.
    N = 80
    t = 2*pi*np.arange(N)/N
    lam = 4*np.sin(t/2)**2
    f = np.abs(np.fft.fft(np.ones(h), n=N))**2/(h*N)
    a = np.add.outer(lam, lam)
    w = np.multiply.outer(f, f)
    out = 0.
    for x, u in zip(t, f):
        z = a[:, :, None] + lam + 4*np.sin(x/2)**2
        z[z == 0] = 1
        out += u*np.cos(3*h*x)*np.sum(w[:, :, None]*f*(a[:, :, None]/z))
    return out


def color(c):
    # Independent check with one-color Gaussian quadrature and three copies.
    x, w = np.polynomial.hermite_e.hermegauss(32)
    y = 2*c*x[:, None]+np.sqrt(1-4*c*c)*x[None, :]
    joint = np.sum(np.outer(w, w)*np.exp(-.5*(x[:, None]**2+y**2)))/(2*pi)
    np.testing.assert_allclose(joint**3, (4-4*c*c)**(-1.5), atol=2.e-13, rtol=0)
    return (4-4*c*c)**(-1.5)-1/8


if __name__ == '__main__':
    for h in (1, 2, 4, 8, 16, 32):
        c = slab(h, 96)
        np.testing.assert_allclose(c, slab(h, 144), atol=3.e-8)
        if h in (1, 2):
            np.testing.assert_allclose(c, explicit(h), atol=1.e-6)
        print(f'h={h:2}  covariance={c:.9f}   bounded test excess={color(c):.5g}')
