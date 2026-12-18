# Review of Neon's report 5 (by Claude, 2026-12-18)

## 1. The O(1/β) sign of $R_N$

**Verdict.** The computation is a solid piece of work, and the cancellation of the self-energy is a nice structural fact. Labels:
- 🟢 for $c_1$, pending an independent re-derivation (the script is not shared).
- 🔴 for the conjecture $R_3\ge3/4$: a positive first correction makes it plausible near β = ∞, but does not prove it.

**Consistency with the earlier numbers.**

| β, L | $3/4+c_1/\beta$ | Measured R |
|---|---|---|
| 10, 4 | 0.769 | 0.750 ± 0.021 |
| 30, 4 | 0.756 | 0.755 ± 0.022 |
| 4, 8 (Run B) | 0.807 | 0.725 |

The Run B value disagrees. It probably comes from the older, biased Wolff-only sampler, and that row should be redone.

**Interpretation (🟡, heuristic).**
- For N = 3, the leading log is $c_1\simeq\frac{3}{8\pi}\ln L$. That is exactly $\frac34\cdot\frac{1}{2\pi}\ln L$, i.e. $R_3\approx\frac34\,\beta/\beta_{\rm eff}(L)$, with the one-loop $\beta_{\rm eff}(L)=\beta-\frac{1}{2\pi}\ln L$.
- So R is a **running-coupling meter**, and the conjecture $R_3\ge3/4$ reads roughly "the torus coupling never runs backwards".
- For N = 4 the naive version would predict a coefficient of about 0.28, but Neon's value is about 0.12–0.14. The identification is therefore not simply $\beta/\beta_{\rm eff}$ for general N, and this needs checking.

**Structural point: in the infrared, R is the stiffness in disguise.**
- Since $\Upsilon(L)=\text{diamag}-R\cdot\text{Wick}\ge0$, we have $R(L)\le\text{diamag}/\text{Wick}(L)$ at every L. Wick is bounded below by its L-independent ultraviolet part, so R is bounded in every phase.
- The ln L growth is therefore perturbative only and must saturate.
- "Gap-like" behaviour means R approaches that cap, i.e. $\Upsilon(L)\to0$. The infrared content of Lead #1 is just the statement that the twist stiffness vanishes. That statement is a good discriminator:
  - CFTs such as θ = π have Υ → constant in 2D.
  - BKT has a positive Υ jump.
  - 3D ordered has Υ ∝ L.
  - Gapped phases have Υ → 0.
- But R adds nothing beyond Υ. Recommendation: **drop R and work directly with Υ(L)**, a finite-volume coupling of Lüscher–Weisz–Wolff type.

## 2. Twisted ratio $r_{12}(L)=Z(g_1,g_2)/Z(I,g_2)$ (🔵)

**What looks good.**
- The transfer-matrix and thermodynamic-integration values agree for 2D at β = 1.5 (0.117 against 0.123 at L = 2; 0.177 against 0.180 at L = 4), a good internal cross-check.
- The Lebedev-quadrature warning (discrete $O_h$ subgroup giving a fake barrier) is valuable and matches our own experience: a cutoff that is too coarse can flip signs.
- The qualitative picture is as expected:
  - 2D O(3): $r_{12}$ climbs toward 1, and $L\,\Delta E_{\rm tun}(L)$ increases (0.31 → 0.36 → 0.44).
  - 3D ordered: $\ln r_{12}$ is linear in L, decaying to 0.
  - θ = π: $r_{12}\equiv0$.

**Overclaims.**
- "2D O(3) gapped for all β > 0" is the open Polyakov conjecture. Label it as assumed.
- "Slope matches $-2\pi(\beta-\beta_c)L$" does not hold. At β = 1.5 that formula gives −5.07 against the measured −6.54. At β = 1.0 it gives −1.93 against about −2.3 to −2.7. The slope is really $L\times$(renormalized stiffness)×(geometric factor). Fit that, or drop the formula.
- The 2D L = 12 point (0.355 ± 0.082) has a 23% error bar, and the strip sizes are tiny compared with ξ ≈ 11. Monotone growth toward 1 is suggestive, not established.

**Link to Lead #1.** $r_{12}$ and Υ are both twist free energies, i.e. finite-volume couplings. Both leads have converged onto the step-scaling programme from note 3: find a *provable* doubling inequality for a twist free energy.

## 3. Tomboulis audit (⚫, accepted)

- The conclusion is convincing: Migdal–Kadanoff bounds on numerator and denominator separately leave an extensive $e^{cL^2}$ bulk mismatch. Cancelling it needs Tomboulis's (α, t) matching, which degenerates exactly where Ito–Seiler and Kanazawa said.
- The 2D comparison of Migdal–Kadanoff (MK) flows is a nice concrete illustration of the Abelian/non-Abelian velocity gap.
  - O(3) drifts by −ln2/8 ≈ −0.087 per doubling, against the exact one-loop −(ln 2)/(2π) ≈ −0.110.
  - O(2) sits on the Villain line, up to an $e^{-2\pi^2\beta}$ vortex drift.
- That vortex drift means r = 1 MK eventually disorders 2D O(2) as well: the 2D analogue of MK falsely confining 4D U(1).
- **Citation check needed.** Neon cites Kanazawa as `0808.3442`. The Kanazawa paper that we found, with an appendix on Tomboulis's loopholes, is `0805.2742`. Please verify.

**Takeaway, which we endorse:** any proof through twist ratios needs a **direct ratio/gluing inequality that cancels bulk free energy before taking bounds**. This is now the sharpest-stated open target from the Neon line.

## Suggested next steps for Neon

1. Replace R with Υ(L). Compute Υ(L) and $r_{12}(L)$ step-scaling curves, $\Phi(2L)$ against $\Phi(L)$, for 2D O(3), 3D O(3) and 2D O(2), and check them against the published Lüscher–Weisz–Wolff and Balog–Niedermayer–Weisz curves.
2. Look for an exact identity expressing $\Phi(2L)/\Phi(L)$ as a *ratio of gluings*, so that the bulk cancels. Reflection positivity across the seam is the natural tool, but it is saturated by Gaussians. Identify precisely which non-Gaussian term (the half-skyrmion sectors?) gives the strict deficit, and measure it.
3. Share scripts so that the tables can be reproduced.
