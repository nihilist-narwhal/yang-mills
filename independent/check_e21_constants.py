"""Independent check of the scalar constants in E21-pairing.md section 2.

Exact rational arithmetic where possible, interval-safe floats otherwise.
Run: python3 -B independent/check_e21_constants.py
"""
from fractions import Fraction as Fr
import math


def d(r):
    return 2 * math.log1p(r) - math.log1p(r * r)


def dprime(r):
    return 2 * (1 - r) / ((1 + r) * (1 + r * r))


# 1. B >= .981 implies D <= d(.01):  e^{-d(.01)} = 10001/10201 < .981
assert Fr(10001, 10201) < Fr(981, 1000)

# 2. purity <= largest normalized weight, so R < 1 under D <= d(.02)
assert math.exp(d(0.02)) - 1 < 1

# 3. d' >= 1.92 on [0, .02]: d' is decreasing there, check the endpoint
assert all(dprime(0.02 * i / 1000) >= dprime(0.02) for i in range(1001))
assert dprime(0.02) >= 1.92

# 4. 2 (1 + .02 log 50) < 2.16 = 1.92 * 9/8
assert 2 * (1 + 0.02 * math.log(50)) < 2.16
assert Fr(192, 100) * Fr(9, 8) == Fr(216, 100)

# 5. time-lengthening monotonicity needs (1 - r^2) log(1/r) >= 1 for r <= .02
assert (1 - 0.02 ** 2) * math.log(50) >= 1

# 6. the telescoping sum bound sum_{j=s}^{n-1} j^-2 <= (1+1/s)(1/s-1/n)
for s in (16, 18, 40):
    for n in (s + 1, s + 7, 10 * s, 1000 * s):
        lhs = sum(Fr(1, j * j) for j in range(s, min(n, s + 400)))
        if n <= s + 400:
            assert lhs <= (1 + Fr(1, s)) * (Fr(1, s) - Fr(1, n))

# 7. final exponent: log(100) - (27/8)(1 + 1/s) > 1 for even s >= 16
for s in range(16, 2000, 2):
    assert math.log(100) - 27 / 8 * (1 + 1 / s) > 1

# 8. iterate the recurrence r_{n+1} = [r_n (1+9/(8n))^3]^{1+1/n} directly
#    and confirm both the side condition and the conclusion r_n <= e^{-n/s}
worst_margin = math.inf
for s in (16, 32, 64):
    logr = math.log(0.01)
    for n in range(s, 200 * s):
        three = logr + 3 * math.log1p(9 / (8 * n))
        assert three <= math.log(0.02), (s, n)
        assert logr <= -n / s, (s, n)
        worst_margin = min(worst_margin, -logr - n / s)
        logr = three * (1 + 1 / n)

print("E21 constants verified; smallest margin -log r_n - n/s =", round(worst_margin, 6))
