"""Static, charged transverse Gaussian modes in a commuting SU(2) background."""
import numpy as np
from scipy.integrate import quad


def omega(x):
    return 2*np.arcsinh(np.sqrt(x))


def shift(L, theta):
    indices = np.arange(L)
    def eig(angle):
        return np.sin((np.pi*indices+angle/2)/L)**2
    base = eig(0.)
    plane = base[:, None]+base[None, :]
    # Subtract before summing. Avoid the subtraction of two extensive totals.
    total = 0.
    for p, q in zip(base, eig(theta)):
        total += np.sum(omega(plane+q)-omega(plane+p))
    zero = omega(np.sin(theta/(2*L))**2)
    return 2*L*np.array([total, zero, total-zero])


def fourier_bound(M):
    # Cubic cutoff. The max-norm shell k has 24 k^2+2 points.
    k = np.arange(-M, M+1, dtype=float)**2
    plane = k[:, None]+k[None, :]
    val = 8/np.pi**2*sum(np.sum((plane+n*n)**(-2)) for n in range(1, M+1, 2))
    return val, val+4/np.pi**2*(24/M+2/(3*M**3))


if __name__ == '__main__':
    for x in (.01, .2, 1.2, 3.):
        actual = quad(lambda t: np.log(4*(x+np.sin(t/2)**2)), 0, np.pi)[0]/np.pi
        assert abs(omega(x)-actual) < 1e-11
    lo, hi = fourier_bound(200)
    assert hi < 2*np.pi
    print(f'scaled full half-turn limit in [{lo:.6f}, {hi:.6f}]')
    print('side   all modes  constant  nonconstant  (times side)')
    for L in (2, 4, 8, 16, 32, 64, 128):
        all_modes, zero, rest = shift(L, np.pi)
        print(f'{L:4} {all_modes:11.7f} {zero:10.7f} {rest:12.7f}')
        assert all_modes > 0 > rest
        assert abs(shift(L, 2*np.pi)[0]) < 1e-6
    assert lo < all_modes < hi
