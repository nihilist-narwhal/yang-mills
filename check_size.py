"""Measure delayed terms in the two-loop scalar inverse covariance."""
import numpy as np
from check_valley import model


def probe(transfer, top, ground, excited, initial, var, gap):
    # C_m for m>=1 is (initial, (S/top)^(m-1) initial) / var.
    overlap = (excited@initial)**2*np.exp(gap)/var
    assert 1e-5 < overlap < 1+1e-8
    n = 4096
    C = np.zeros(n)
    C[0] = 1.
    v = initial.copy()
    # Truncate by the spectral bound, also at 0.8 times the measured rate.
    for m in range(1, 1024):
        C[m] = C[-m] = initial@v/var
        if np.exp(-.2*gap*(m+1))/(1-np.exp(-.2*gap)) < 1e-7:
            break
        v = transfer(v)/top
        v -= (ground@v)*ground
    else:
        raise AssertionError('increase lag cutoff')
    spectrum = np.fft.fft(C).real
    assert spectrum.min() > 0
    K = np.fft.ifft(1/spectrum).real
    assert K[1:n//2].max() < 1e-9
    # Fraction of K(0 frequency) spent at the true edge, using only J_1.
    budget = 1/spectrum[0]
    share = -2*K[1]*(np.cosh(gap)-1)/budget
    nearest = np.arccosh(1+budget/(-2*K[1]))
    assert 0 < share <= 1+1e-8
    # Exact sum-rule difference, paying for the short range n*g <= 1/2.
    def spent(t):
        moments = 1 + 2*C[1:m+1]@np.cosh(t*gap*np.arange(1, m+1))
        return budget-1/moments
    short = (np.sinh(.8*.5/2)/np.sinh(.4*.5/2))**2
    lower = 1-short*spent(.4)/spent(.8)
    print(f' {gap:9.6f} {overlap:8.5f} {budget:9.6f} {1-share:10.6f} {nearest:10.6f} {lower:10.6f}', flush=True)
    return np.array([gap, overlap, budget, 1-share, nearest, lower])


if __name__ == '__main__':
    print('beta cutoff   gap    weight   K(0)   delayed fraction  local rate   tail bound')
    for beta, cuts in [(4, (8, 10)), (16, (16, 20)), (64, (32, 40)),
                       (256, (56, 72)), (1024, (80, 96))]:
        results = []
        def record(*args):
            results.append(probe(*args))
        for cutoff in cuts:
            print(f'{beta:4} {cutoff:5}', end='', flush=True)
            model(beta, cutoff, cutoff+(12 if beta <= 64 else 24), inspect=record)
        assert np.max(abs(results[1]-results[0])) < 1e-4
