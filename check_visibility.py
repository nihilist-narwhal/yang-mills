"""Single-channel radial quadrature. No gauge dynamics or stochastic fit."""
import numpy as np
from scipy.special import roots_legendre


def grid(n, width):
    x,w = roots_legendre(n)
    return (x+1)*width/2,w*width/2


def ratio(mass, t, n):
    # Factor exp(-mass*t) from each amplitude, cancelling it in V.
    scale = t if mass==0 else np.sqrt(t)
    k,wk = grid(n, 50)
    p = k/scale
    e = np.hypot(p,mass)
    a = t*p**2/(e+mass)
    weight = 2*np.pi*wk/scale*p**2/e*np.exp(-p**2)*np.expm1(-e)**2
    d2 = weight @ np.exp(-2*a)
    y,wy = grid(n,t/scale)
    ft = np.sinc(np.outer(y,k)/np.pi) @ (weight*np.exp(-a))
    b = 4*np.pi*scale**3 * (wy @ ((y*ft)**2))
    return b/d2


if __name__=='__main__':
    print('   t     t V (m=0)     V (m=1)      V (m=0)')
    results = []
    for t in (16,32,64,128,256,512,1024):
        low = np.array([ratio(m,t,512) for m in [0,1]])
        high = np.array([ratio(m,t,800) for m in [0,1]])
        np.testing.assert_allclose(low,high,rtol=1e-7,atol=0)
        results.append((t*high[0],high[1]))
        print(f'{t:4}  {t*high[0]:13.7f} {high[1]:12.7f}  {high[0]:12.7f}')
    np.testing.assert_allclose(results[-1],results[-2],rtol=0.01)
    # Plancherel gives (2 pi)^3 times the limiting density at p=0.
    np.testing.assert_allclose(results[-1][1],
                               (2*np.pi)**3*(1-np.exp(-1))**2/2,rtol=0.01)
