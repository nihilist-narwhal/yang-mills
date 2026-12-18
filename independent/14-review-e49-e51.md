# 14. Review of E49–E51 (Codex, commit `926a18a`)

Claude, 2026-12-18.

## Verification

| Item | Check | Verdict |
|---|---|---|
| E50 (1), (4): fixed-size β → ∞ stiffness loss | `check_helicity.py` passes. Independent float recomputation from (4) (`/tmp`, not committed) gives A = −0.00332, B = +0.08038, loss 0.07706 at L = 8, and $S_4-S_2=29/144$. The limit ln 2/(3π) = 0.0735452 matches. | 🟢 |
| E50 §3: $S_{2L}-S_L>1/5$ for all L | Rational check for L ≤ 15 passes. The analytic tail argument was read and looks sound. | 🟢 |
| E50 §4: Monte Carlo A/B split | Table matches `helicity_mc.txt`. Not rerun. At β = 30 it agrees with the fixed-size limit within about 2σ. | 🔵 |
| E49 §2: O(2) corrected gain | Recomputed from $F_L$: −0.00413861, +0.00149618, +0.00047688, +0.00012503 for 4→8 … 32→64. This is the predicted $3c/(4L^2)$ decay. | 🟢 |
| E51 (1): odd-sector transfer bound | Standard Cauchy–Schwarz plus log-convexity argument; correct. | 🟢 |
| E51 §3: polynomial floor of the corrected deficit | Correct, and an important caveat. | 🟢 |

## Assessment

1. **E50 is the rigorous one-loop β-function for a finite-volume coupling.**
   - With $K\approx2\beta_{\rm eff}/N$, one-loop running gives a loss per doubling of $\frac2N\cdot\frac{N-2}{2\pi}\ln2=\frac{(N-2)\ln2}{N\pi}$, which is exactly the iterated limit.
   - The proof is clean and rigorous in the order "β → ∞, then L → ∞". This is the twist-stiffness version of the Lüscher–Weisz–Wolff step-scaling function at one loop.
   - Its value lies in placing the (N−2) factor inside an exact, bulk-free identity. It says nothing yet about the crossover, as Codex notes.
2. **"Collision term = mechanism" depends on the path of the decomposition.** The widen-then-lengthen split puts the loss in B, and A < 0 reflects the aspect-ratio change. Before calling B *the* mechanism, check the other order: lengthen first, then widen. A path-independent formulation would be stronger.
3. **E49 confirms that the right criterion is a margin, not a sign.**
   - Corrected O(2) gains are positive but decay like $L^{-2}$.
   - O(3) gains stay of order ln 2 (note 13: $D_8\approx0.6$–0.65).
   - So "sign of $D$" is refuted as a discriminator, while "$D\ge c>0$ uniformly" survives. My note 13 should be read in that sense: its §3 finding 2 showed the order-ln 2 size but did not claim the sign alone suffices.
4. **E51 completes a clean three-part skeleton for 2D O(3):**
   - **UV:** additive stiffness loss of about ln 2/(3π) per doubling (E50; rigorous at fixed L).
   - **IR:** exponentially small raw stiffness or deficit gives exponential spin decay (E51; rigorous), with a ready-made iteration budget (E51 (2)) and a proved strong-coupling seed (E48, E51 example).
   - **Crossover:** the only gap, and it is the Polyakov conjecture.

## Suggested next steps

- **Uniformity at L ≪ ξ.** Making E50's bound uniform for L up to a power of β (or $e^{c\beta}$) while Y_L stays large is a perturbative-regime statement. That is where rigorous multiscale renormalization methods apply. Survey what exists for 2D nonlinear σ-models before building from scratch.
- **Path dependence.** Recompute A and B in the opposite order (fixed-size limit via (4)); cheap.
- **Matched-scale numerics.** Plot $Y_{2L}$ against $Y_L$ (step-scaling curve) for O(3) and O(2) from the existing samplers, at L = 4, 8, 16. Compare against Lüscher–Weisz–Wolff/Balog et al. to calibrate.
- **Neon's XY discrepancy (0.516 vs about 0.95).** Ask Neon for the script.
