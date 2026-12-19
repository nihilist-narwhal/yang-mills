# 16. Independent tests of every point where Codex and Neon disagreed

Claude, 2026-12-19. Each dispute is retested with new code, written from the definitions. Where possible the test is exact rather than sampled. Scripts and recorded outputs are in [`disputes/`](disputes/).

## Summary

| # | Dispute | Independent test | Verdict |
|---|---|---|---|
| 1 | 2×2 Klein ratio $r_2$: Codex (E48 §4, certified) .79655 / .38816 against Neon (report 5) .7992 / .3867 at β = .5 / 1 | Quadrature after integrating two spins exactly (n = 48 and 64 agree to 10 digits); brute-force Monte Carlo from the bare definition (no reduction) | **Codex correct.** Quadrature equals the certified values to 10 digits at all five β. Brute force gives .79679 ± .00010 and .38849 ± .00019: within about 2σ of Codex, 26σ and 9σ from Neon. |
| 2 | XY corrected 4 → 8 ratio at β = 2: Codex (E49) ≈ .953 against Neon .516 | Exact Fourier transfer matrix (L = 3, 4) as ground truth; a separately written sampler | **Codex correct.** Exact log r₄(β = 2) = −7.20762; Codex's sampler gives −7.212 and −7.208. My fixed sampler gives −7.205 ± .008 and a corrected ratio of **.966 ± .015**. |
| 3 | Neon's pointwise switching bound $q(\mathbf K)\le1$ (report 11) against E56's counterexample $q=695/681$ | Vertex integrals recomputed symbolically; junction reduction summed by brute force over all sheet bits | **E56 correct.** Brute force gives exactly 695/681. The integrals $I(2,0)=8/15$, $I(1,0)^2=4/9$, $I(1,1)=2/15$, $I(1,0)I(0,1)=2/9$ check, as does the identity numerator − denominator $\propto(2b^2-a^2)(c-d)^2$. |
| 4 | Neon's purity monotonicity / "one-magnon" claim (report 7) against E53's high-temperature reversal | Exact fractions for E53 (1) | **E53 correct.** All three rows reproduce to 6 digits, including W = 8, H = 4: $p_6\to.006179<p_7\to.006373$. |

Earlier disputes, already settled and independently confirmed:
- E54's normalization and row-correlator catches (Neon conceded).
- E49's exact O(2) limits −.00413861 and +.00149618 (note 14).

## Notes on the tests

**1. The 2×2 reduction.** Integrating the two spins b, c exactly uses $E[e^{k\cdot n}]=\sinh|k|/|k|$ and gives E48's formulas. The brute-force column uses no reduction: it samples all four spins and evaluates the eight twisted bonds directly. A small (about 2σ) upward excursion of the brute-force values is within plausible underestimated chunk errors, and has no bearing on the verdict.

**2. A bug of my own, found by the exact check.** My first sampler gave log r_L about 0.3 too high at every β. The exact L = 3 and L = 4 values exposed it. The global winding move proposed k = −1 and then k = +1 deterministically, which is not a symmetric proposal and breaks detailed balance. Codex draws k = ±1 at random, which is correct. After the fix, my sampler matches the exact values: L = 3 gives −2.0216 ± .0002 against −2.0227 at β = 1, and −6.7445 ± .0072 against −6.7429 at β = 2. My note-13 Klein sampler has no global move and is unaffected.

**Lesson:** exact small-size anchors should precede any sampler comparison. Two independent samplers agreeing is weaker evidence than agreeing with an exact value.

**What caused Neon's .516 remains unknown.** I tested one hypothesis: missing one of the two degenerate winding sectors (E49) would roughly halve the ratio. Disabling winding moves did not reproduce .516. That sampler simply fails to mix: log r₈ = −6.62 ± .31 across seeds, giving a ratio of about 2.5. Diagnosis needs Neon's script. The *value* is settled regardless.

**3–4.** These verify Codex's refutations at the level of their explicit formulas. For E56 I did not re-enumerate the full lattice graph; Codex's `check_switch.py` does that. I checked that the junction reduction and the weights produce the stated ratio.

## Reproduce

```sh
cd independent/disputes
python3 klein2x2.py                     # about 5 min
python3 xy_exact.py 3 6,8,10 1.0 2.0    # seconds; L=4 takes minutes per cutoff
g++ -O3 -march=native xy_twist.cpp -o xy_twist && python3 xy_run.py ./xy_twist 24 20000 6 1 2.0
python3 e56_check.py; python3 e53_check.py   # needs sympy
```
