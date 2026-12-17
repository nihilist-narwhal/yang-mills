"""SU(2) common-neighbor test. No spatial magnetic action in this control."""
from math import pi, exp, log, cos
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq


def peak(beta, steps):
    # Fold opposite radii. Use a conservative geometric upper tail for odd n.
    end = 241
    n = np.arange(1, end+1, 2)
    a = (ive(n, beta)/ive(1, beta))**steps
    ratio = (1+4/beta)**(-steps)
    tail = (end+2)**2*ratio**((end+1)//2)/(1-ratio*((end+4)/(end+2))**2)
    assert tail > 0
    return (n*n)@a, tail


def first(beta):
    for m in range(max(1, int(.25*beta)), int(.5*beta)+5):
        value, tail = peak(beta, m)
        if value+tail <= 4:
            if m > 1:
                assert peak(beta, m-1)[0] > 4
            return m, value, tail
    raise AssertionError('increase search range')


def angles(beta, steps, rng):
    n = np.arange(1, 61)
    a = (ive(n, beta)/ive(1, beta))**steps
    r = np.linspace(0, pi/2, 10001)
    # Exact cap primitive of each retained character.
    j = n[2::2]
    f = lambda x: (x-np.sin(2*x)/2)/pi
    C = (np.sin(np.outer(r,j-1))/(j-1)-np.sin(np.outer(r,j+1))/(j+1))/pi
    cdf = 2*(f(r)+C@(j*a[2::2]))
    assert (cdf-f(2*r)).max() < 1e-13 and np.diff(cdf).min() > 0
    npts = 50000
    x, y = rng.normal(size=(2,npts,4))
    def unit(z):
        return z/np.linalg.norm(z, axis=1)[:, None]
    x, y = unit(x), unit(y)
    dot = lambda x,y: np.sum(x*y, axis=1)
    D = np.arccos(dot(x,y).clip(-1,1))
    R = np.interp(f(D), cdf, r)
    assert np.min(2*R-D) > -1e-7
    def kernel(angle):
        return np.sin(np.outer(angle,n))@(n*a)/np.sin(angle)
    near = kernel(R)
    far = kernel(pi-R)
    assert min(near.min(), far.min()) > -1e-9
    R = np.where(rng.random(npts)*(near+far) < near, R, pi-R)
    axis = unit(x+y)
    diff = unit(x-y)
    noise = rng.normal(size=x.shape)
    tangent = unit(noise-axis*dot(noise,axis)[:,None]-diff*dot(noise,diff)[:,None])
    t = (np.cos(R)/np.cos(D/2))[:,None]
    z = t*axis+np.sqrt(1-t*t)*tangent
    assert np.max(abs(dot(x,z)-dot(y,z))) < 1e-12
    assert np.max(abs(dot(z,z)-1)) < 1e-12
    assert np.max(abs(dot(x,z)-np.cos(R))) < 1e-12
    for k in range(2,7):
        sample = np.sin(k*R)/(k*np.sin(R))
        assert abs(sample.mean()-a[k-1]) < 6*sample.std()/np.sqrt(npts)
    print('sampled first harmonic, target, endpoint moment', dot(x,z).mean(), a[1], dot(x,y).mean())


if __name__ == '__main__':
    n = np.arange(1, 101, 2)
    c = brentq(lambda t: (n*n)@np.exp(-t*(n*n-1)/2)-4, .2, .5)
    print('asymptotic steps/beta, surviving correlation, geometry ceiling',
          c, exp(-1.5*c), 32/(15*pi))
    for beta in [8, 16, 32, 64, 128, 256, 512, 1024]:
        m, val, tail = first(beta)
        print(f'beta {beta:4} first {m:4} ratio {m/beta:.6f} peak {val:.6f} upper tail {tail:.1e}')
    angles(64, first(64)[0], np.random.default_rng(655))
