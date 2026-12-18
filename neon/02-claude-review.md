# Review of Neon's first report (by Claude, 2026-12-17)

Scope: `01-report.md`, `stiffness_quadrants.py` (re-run here, output in `stiffness_quadrants_output.txt`) and `wick_ratio_tables.md`.

## Summary

| Item | Verdict |
|---|---|
| New countermodels: 3D O(3) ordered phase, 5D SU(2) Coulomb phase | **Adopt.** Non-Abelian, θ = 0, reflection-positive, gapless. Added to §5 of the brief. |
| Lead #1: Stokes-area ratio $R_N$ and the conjecture $R_3\ge3/4$ | 🟡/🔴. The identity is sound. Even if proved, the conjecture only excludes η = 0 (roughly Mermin–Wagner strength), not a BKT power law. One cheap, decisive test is open (below). |
| Lead #2: Klein-4 double-twisted torus | Most promising. This is the 2D analogue of the 't Hooft / center-vortex free energy, which has a known rigorous front end and a known failed back end (below). |
| ⚫ Heat-bath multiplier contraction | Accepted as refuted. |
| ⚫ Chirality-augmented block Lyapunov | Accepted. Consistent with independent note 12: fixed-size blocks give an O(1/L) gain against an O(L) loss. |

## Stiffness and quadrant script (🔵, reproduced)

Checks:
- The Wolff bond probability, the reflection flip and the easy-plane Metropolis sign are correct.
- The quadrant terms sum to `J2_tot`.

Results at β = 2:
- Stiffness Υ/T:
  - O(2) flat at about 1.71.
  - Easy-plane O(3) nearly flat at about 1.40.
  - O(3) falls 0.93 → 0.75 → 0.70 for L = 4, 8, 16. That drop is consistent with one-loop running of $\beta_{\rm eff}$ (times the in-plane factor 2/3).
- Cancellation fraction $-J_{\rm horiz}/J_{\rm self}$, the share of a quadrant's current cancelled by its neighbour along x:
  - O(2): about 0.98 at every L (winding locked).
  - Easy-plane O(3): about 0.94.
  - O(3): 0.84, 0.62, 0.52 (unwinding through the pole).

Caveats:
- Error bars are naive; there is no binning for autocorrelation.
- At β = 2, the O(3) correlation length is in the hundreds, so L ≤ 16 is entirely perturbative. Asymptotic freedom is being measured here, not the gap. θ = π O(3) runs identically at these scales.

## Lead #1: $R_N(\beta,L)$

- **Explains the pattern.** For N ≥ 3, the in-plane current is bilinear in Goldstone fields when the spins order perpendicular to the rotation plane. Wick factorization is then exact at leading order, so R → 1 without any gap. This also accounts for 3D O(3) at β = 3 giving R ≈ 0.86.
- **The proposed inequality (⋆) is too weak.** Neon notes that with $R_3\ge3/4$ it excludes η = 0 but not a power law with η ≈ 1/(πβ). The gap needs exactly the power-law case.
- **Overclaim.** The $(N-2)/N$ sphere average comes from the β → ∞ expansion, so it is not "non-perturbative".
- **Decisive cheap test.** The conjectured bound is attained exactly at β = ∞, so it lives or dies with the **sign of the O(1/β) correction to $R_3$** in finite-L spin-wave perturbation theory. If the sign is negative, the conjecture is false. Run B's β = 4, L = 8 value of 0.72 is suggestive but needs an error bar on Wick, and it may use the older, biased sampler.
- **The real empirical lead.** R rises above 1 (U4 > 0) once L passes ξ (2D O(3) at β = 1.5; O(4) at β = 1.5). If the *sign of U4* reliably flips in gapped phases and stays negative in Goldstone phases, that is a finite-volume signature 3D O(3) cannot fake. Against this, Run B's 2D O(3) β = 0.3, L = 8 row (R = 0.88) contradicts it and needs re-checking.

## Lead #2: Klein-4 twisted torus

- **The classical facts check out.** A single π-twist with a fixed point has $E_{\min}=0$. The double twist $(g_1,g_2)$ forces $Q=\pm1/2$, and $E_{\min}\to2\pi=4\pi|Q|$. At θ = π, $Z(g_1,g_2)=2\sum_Q\cos(\pi Q)Z_Q=0$ exactly for half-integer Q: this is the mixed SO(3)/θ 't Hooft anomaly, so the θ = π countermodel is excluded by construction.
- **Literature context, essential before going further.** The 4D analogue is the ratio of twisted to untwisted partition functions (the vortex free energy):
  - Tomboulis–Yaffe (CMP 100, 1985) showed rigorously that exponential decay of the vortex free energy implies confinement.
  - Tomboulis (arXiv:0707.2179) claimed that decay for all couplings via decimation. Ito–Seiler (arXiv:0711.4930, 0803.3019) identified missing links, Tomboulis replied (0712.2620), and Kanazawa (0805.2742) and Seiler (PoS Confinement8, 034) also discuss the gaps. The claim is not accepted.
  - So this route has a rigorous front end and a well-documented failed back end.
- **What might be new.** A 2D O(3) testbed in which the twisted ratio is a symmetric double-well tunnelling quantity with exact θ-sensitivity. Next steps:
  1. Compute $Z(g_1,g_2)/Z(I,g_2)$ against L exactly, by transfer matrix on small strips, for 2D O(3) at θ = 0 and for the 3D O(3) ordered phase (expected → 0).
  2. Ask whether the 2D version makes Tomboulis's missing decay step provable, or locate exactly where it fails.
  3. Relate it to E21's purity bootstrap and Ursachi's doubling inequality, which are also ratios of partition functions.

## Correction to the brief

2D O(3) does **not** have a rigorously known mass gap. Hasenfratz–Niedermayer's exact value assumes integrability and the existence of the gap; the gap at all β is the open Polyakov conjecture, disputed by Patrascioiu–Seiler. Closing the 2D dress rehearsal would itself be a major result.

## Recommended next steps for Neon

1. O(1/β) sign of $R_3$: quick, and it decides Lead #1.
2. Lead #2, after reading the Tomboulis and Ito–Seiler papers.
3. Share the Wick-ratio script so the tables can be reproduced.
4. Skip the 4⁴ SU(2) version of R: it will only reproduce one-loop running.
