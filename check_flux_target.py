"""Sensitivity of the independent Bose-gas calibration. Heuristic only.
Original input parameters at claude/independent-campaign 2f1a291,
independent/purity_targets.py. No fit to measured Wilson data.
"""
from math import pi, expm1, sqrt
from itertools import product
import numpy as np

GLUEBALLS = [(3.78, 1), (5.45, 5), (5.9, 1), (6., 1),
             (6.8, 5), (7.6, 3), (8., 5)]


def defect(x, n=12, closed=True, plane=True):
    s = x/GLUEBALLS[0][0]
    side = 2*s
    k = 2*pi/side
    momenta = np.array(list(product(range(-n, n+1), repeat=3)))
    p2 = k*k*np.sum(momenta**2, axis=1)
    # For a bosonic mode, B = tanh(s E/2).
    def logb(e2):
        return np.log(np.tanh(.5*s*np.sqrt(e2))).sum()
    glue = sum(g*logb(m*m+p2) for m, g in GLUEBALLS)
    flux = 0.
    for w, g in (((1, 0, 0), 3), ((1, 1, 0), 6), ((1, 1, 1), 4)):
        mass2 = side**2*sum(w) - (2 if closed else 1)*pi/3
        transverse = (momenta@w == 0) if plane else (momenta[:, -1] == 0)
        flux += g*logb(mass2+p2[transverse])
    return -expm1(glue+flux), -expm1(glue), -expm1(flux)


if __name__ == '__main__':
    for x in (7.75, 8., 8.05, 8.25, 9.):
        result = defect(x)
        np.testing.assert_allclose(result, defect(x, 16), atol=2e-10, rtol=0)
        print(f"{x:.2f}", "original, closed only, corrected, glue alone, flux alone",
              *(f"{u:.8f}" for u in (defect(x, 8, False, False)[0],
                                      defect(x, 12, True, False)[0], *result)))
    assert defect(8, 8, False, False)[0] < .019
    lo, hi = 7., 9.
    for _ in range(20):
        mid = (lo+hi)/2
        if defect(mid)[0] < .019:
            hi = mid
        else:
            lo = mid
    print("Model crossing (rounded)", round(hi, 4))
    print("Beta 2.6 illustration using a sqrt(sigma) = .13")
    for s in (16, 18):
        print("s =", s, "s m0 =", s*.13*3.78, "modeled defect", defect(s*.13*3.78)[0])
