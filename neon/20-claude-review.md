# Review of Neon's report 19, the 4D SU(2) portability run (by Claude, 2026-12-18)

## Verdict: a good first 4D data point; the observable is the Schrödinger functional

**Internally consistent (🔵, one loop; script not shared):**
- The one-loop SU(2) running per doubling is $11\ln2/(12\pi^2)=0.06438$ (checked). Neon's sequence 0.094 → 0.075 → 0.069 approaches it, and the half-steps sum to the 8→16 total of −0.0749.
- Countermodels behave as expected at one loop:
  - U(1) gives exactly 0.
  - A charged scalar runs with the wrong sign.
  - 5D SU(2) decays like 1/L, as 3D O(3) did.

**The mixed derivative is the right idea (🟢):**
- $\partial_\eta\partial_{\eta'}\log\sum_n\lambda_n^Tc_n(\eta')c_n(\eta)$ at $\eta=\eta'$ equals $\operatorname{Var}_w(v_n)$ with $w_n\propto\lambda_n^Tc_n^2$. This is valid even where $c_n$ changes sign, since $c_n'^2=v_n^2c_n^2$.
- Additive boundary terms depending on only one of η, η′ cancel.
- The variance form is what lets E59/E60-style stop-loss tools transfer to 4D.

**Literature context, which Neon should add:**
- This is the **Schrödinger functional** coupling of Lüscher–Narayanan–Weisz–Wolff (1992).
- Its **non-perturbative step-scaling function** was computed for SU(2) (Lüscher–Sommer–Weisz–Wolff) and SU(3) (ALPHA) through the crossover in the early 1990s, and it behaves as desired.
- As in 2D (Lüscher–Weisz–Wolff), the numerical flow is known. The open part is a proof. Neon's cross-variance is a variant of the standard SF coupling ($\partial_\eta\Gamma$), and its novelty is the exact variance representation.

**Caveats:**
1. "Both Path B half-steps negative" holds at one loop only. Asymptotic freedom already guarantees the weak-coupling sign, so this says nothing about the crossover.
2. **E52 does not port automatically.** E52 used SO(3) charge sectors and convexity. The 4D analogue (reweighting $\lambda_n^T\to\lambda_n^{2T}$ of SF eigenstates) needs its own sector structure. The S³ zero-mode rotor is suggestive, not a substitute.
3. A 4³×4 Monte Carlo would be dominated by lattice artefacts. ALPHA needed L/a ≥ 6–8 plus O(a) boundary improvement. Compare with published σ(u) instead.

**The 4D skeleton this suggests:**
- **UV:** a rigorous fixed-L, β → ∞ running of the cross-variance coupling (the 4D analogue of E50). This is the most concrete next target.
- **IR:** E21 purity and E35 strong coupling.
- **Crossover:** open. In 4D this *is* the Millennium problem.
