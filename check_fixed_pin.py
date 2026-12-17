"""Finite controls for fixed-pin.md. Run with python3 -B -W error."""
from math import cosh, exp, log, sqrt

import numpy as np
from scipy.special import ive


def square(beta, half, n=128, steps=12):
    """SU(2) electric square. Use quadrature-weighted transfer matrices."""
    theta = np.pi * np.arange(1, n + 1) / (n + 1)
    trace = np.cos(theta)
    i, j = theta[:, None], theta[None, :]
    k = (np.exp(beta * (np.cos(i - j) - 1))
         * (-np.expm1(-2 * beta * np.sin(i) * np.sin(j))))
    transfer = np.linalg.matrix_power(k, 4)
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    gap = -4 * log(ive(2, beta) / ive(1, beta))
    assert abs(-log(np.linalg.eigvalsh(transfer)[-2])-gap) < 1e-12

    def power(t):
        return np.linalg.matrix_power(transfer, t)

    # F = trace(-1) - trace(-2). Matrix rows are the near slice,
    # columns are the pin. Compute each incoming prediction afresh.
    z = np.trace(power(2 * half))
    prev = None
    costs = []
    variances = []
    slack = []
    for t in range(steps + 1):
        length = half + t
        num = ((power(t+1) * trace) @ power(half-1)
               - (power(t+2) * trace) @ power(half-2))
        den = power(length)
        assert np.min(den) > 0
        pred = num / den
        rest = power(2 * half - length)
        law = den * rest.T / z
        assert abs(law.sum()-1) < 2e-12
        p = (pred * law).sum(axis=0) / law.sum(axis=0)
        if prev is None:
            pin = p
        assert np.max(abs(pin-p)) < 2e-12
        w = np.sum(law * (pred - p)**2)

        # Antipodal reflection at t replaces the old pin by t-half.
        anti = ((power(t+1) * trace) @ power(half-t-1)
                - (power(t+2) * trace) @ power(half-t-2))
        cap = np.sum(anti**2) / z
        raw = np.sum(law * pred**2)
        assert raw <= cap + 2e-13
        if t == 0:
            assert abs(raw - cap) < 2e-13
        slack.append((cap-raw)/cap)

        # B = trace of the square at t+1. Its expectation against F
        # uses the complementary arc, so it tests a different length.
        right = (transfer * trace) @ power(half-t-1)
        mixed = (num * right).sum() / z
        assert abs(mixed) <= sqrt(w) + sqrt(np.sum(law * p**2)) + 1e-13

        if prev is not None:
            # Independent three-slice computation of the innovation.
            loss = 0.
            for row in range(n):
                weight = prev_den[row, :] * transfer[:, row, None] * rest.T / z
                loss += np.sum(weight * (pred - prev[row, :])**2)
            assert abs(loss - (variances[-1] - w)) < 2e-13
            costs.append(-np.log1p(-loss / variances[-1]))
        variances.append(w)
        prev, prev_den = pred, den
    rate = -log(w/variances[0]) / (2 * steps)
    assert abs(sum(costs)/(2 * steps) - rate) < 2e-12
    return np.array([gap, rate, max(slack)])


def gaussian(omega, half, t):
    """Stationary periodic Gaussian, filtered at -1,-2. Variance one."""
    def c(j):
        return cosh((half-abs(j))*omega)/cosh(half*omega)

    def centered(x):
        # Regress first on the pin then on the residual at x.
        near = c(x+1)-c(x+2)
        pin = c(half-1)-c(half-2)
        r = c(half-x)
        return (near-r*pin)**2/(1-r*r)

    return -log(centered(t)/centered(0))/(2*t)


if __name__ == "__main__":
    print("SU(2) square: beta, L, gap, fixed-pin rate, max relative slack")
    for beta in (32, 128, 512):
        for half in (32, 128, 2048):
            low = square(beta, half)
            high = square(beta, half, 160)
            assert max(abs(low-high)) < 2e-10
            if half == 2048:
                assert abs(high[0]-high[1]) < 1e-10
            print(beta, half, *(f"{x:.10f}" for x in high))
    print("Gaussian: omega, rate L=32, rate L>=20/omega")
    for omega in (.1, .01, .001, .0001):
        short = gaussian(omega, 32, 12)
        long = gaussian(omega, round(20/omega), 12)
        assert abs(long-omega) < 1e-10
        print(omega, f"{short:.9g}", f"{long:.9g}")
    assert short > 100*omega
    # An exact massless continuous spectral law dE on [0,1], with a
    # unit time difference. Compute the reflected integral analytically.
    def signal(t):
        def phi(s):
            return (1-exp(-s))/s
        return phi(2*t) - 2*phi(2*t+1) + phi(2*t+2)

    assert abs((signal(10000)/signal(20000)) - 8) < .001
    print("Continuous edge at zero: doubling ratio approaches 8.")
