"""Two calibrations of the E21 threshold 1 - B <= 0.019 on the periodic box
s x (2s)^3, with B = Tr T^{2s} / (Tr T^s)^2.

(a) Free Maxwell field. The oscillator factor alone gives B_osc >= B, so
    1 - B_osc is a rigorous lower bound on the defect of every compact or
    noncompact U(1) Maxwell theory on this box (the zero-mode and flux
    factors are normalized purities and can only lower B). Scale invariance
    makes it independent of s. If it were below 0.019 the E21 criterion
    would certify a gap for a gapless theory.

(b) A heuristic SU(2) spectrum: a free gas of glueballs and winding flux
    tubes (torelons) with representative continuum masses. This is a model,
    not a theorem. It answers: at what physical size would the real theory
    plausibly pass the test, and what gap fraction 1/(s m) would that certify?

Run: python3 -B independent/purity_targets.py
"""
import itertools
import math


def lattice_vectors(nmax):
    rng = range(-nmax, nmax + 1)
    for n in itertools.product(rng, repeat=3):
        if n != (0, 0, 0):
            yield n


def maxwell_defect(nmax=40):
    # spatial side 2s, momenta p = pi n / s, so s|p| = pi |n|; two polarizations
    logb = 0.0
    for n in lattice_vectors(nmax):
        x = math.pi * math.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2)
        # log Z(t) = -2 sum log(1 - e^{-t|p|});  log B = log Z(2s) - 2 log Z(s)
        logb += 2 * (2 * math.log1p(-math.exp(-x)) - math.log1p(-math.exp(-2 * x)))
    return 1 - math.exp(logb)


# Representative SU(2) continuum spectrum in units of sqrt(sigma), rounded from
# lattice literature (Teper 1998; Lucini, Teper, Wenger 2004). (mass, states)
GLUEBALLS = [(3.78, 1), (5.45, 5), (5.9, 1), (6.0, 1), (6.8, 5), (7.6, 3), (8.0, 5)]


def log_z_gas(t, side, nmax):
    """log Tr e^{-tH} for a free Bose gas on a periodic cube of the given side."""
    total = 0.0
    k = 2 * math.pi / side
    # glueballs with all momenta
    for m, g in GLUEBALLS:
        for n in itertools.product(range(-nmax, nmax + 1), repeat=3):
            e = math.sqrt(m * m + k * k * (n[0] ** 2 + n[1] ** 2 + n[2] ** 2))
            total -= g * math.log1p(-math.exp(-t * e))
    # torelons: flux winding along w of length side*|w|. Nambu-Goto closed
    # ground state in D = 4: E0^2 = (sigma l)^2 - pi sigma (D-2)/3, i.e. the
    # subtraction is 2 pi / 3 (corrected after Codex's review; the first
    # version used pi/3). Momenta n in Z^3 with n . w = 0 (also per review).
    windings = [w for w in itertools.product((-1, 0, 1), repeat=3)
                if w != (0, 0, 0) and next(c for c in w if c != 0) == 1]
    for w in windings:  # 13 unoriented directions
        length = side * math.sqrt(sum(c * c for c in w))
        e0sq = length ** 2 - 2 * math.pi / 3  # sigma = 1
        if e0sq <= 0:
            return math.inf  # Hagedorn-like breakdown: box too small for this model
        for n in itertools.product(range(-nmax, nmax + 1), repeat=3):
            if n[0] * w[0] + n[1] * w[1] + n[2] * w[2] != 0:
                continue
            e = math.sqrt(e0sq + k * k * (n[0] ** 2 + n[1] ** 2 + n[2] ** 2))
            total -= math.log1p(-math.exp(-t * e))
    return total


def gas_defect(s, nmax=8):
    side = 2 * s
    return 1 - math.exp(log_z_gas(2 * s, side, nmax) - 2 * log_z_gas(s, side, nmax))


if __name__ == "__main__":
    md = maxwell_defect()
    print(f"(a) free Maxwell on s x (2s)^3: 1 - B >= {md:.4f}  (threshold 0.019)")
    assert md > 0.019

    m0 = GLUEBALLS[0][0]
    print("(b) SU(2) glueball + torelon gas, units sqrt(sigma) = 1")
    print("    s*m0   s*sqrt(sigma)   2s (fm, sqrt(sigma)=440 MeV)   1-B")
    passed = None
    for i in range(8, 61):
        x = i / 4  # s * m0
        s = x / m0
        dfct = gas_defect(s)
        if passed is None and dfct <= 0.019:
            passed = x
        if i % 4 == 0 or (passed == x):
            print(f"    {x:5.2f}   {s:8.3f}        {2 * s * 0.1973 / 0.44:8.2f}              {dfct:.4f}")
    print(f"    first passing s*m0 on this grid: {passed}")
    print(f"    certified gap would then be >= m0 / {passed}")
