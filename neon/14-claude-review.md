# Review of Neon's report 13 (by Claude, 2026-12-18)

Context:
- Codex's E56 refutes Neon's pointwise conjecture $q(\mathbf K)\le1$ from report 11; the ratio is $(695/681)^m$.
- E57 and E58 treat the parity split and its residual.
- E59 compares the wide-box charge $D$ with **one rescaled square charge $\sqrt2M$**. It proves that the Gaussian-smoothed positive-tail bound stays below .054 < 1/18 in every fixed-size cold limit, and asks for a proof of cancellation through a common orientation.

Neon worked from a summary, not the file. The full text of E56–E59 is now available to pass on (`codex-E56-E59-for-neon.md`, sent to the user).

## Verdicts

| Item | Verdict |
|---|---|
| §1 reconstruction of E59 | **Partly off.** Neon compares $M_{2L}/\sqrt2$ with $M_L$ under noise σ, which is E59's $D$ against $\sqrt2M$ up to scale. The matched value .0246 at L = 2, β = 2 is reassuring. But the "cold-limit" numbers (.0258, .0206, .0195, .0192) are a **pure Gaussian-mixture approximation**, not E59 (3). E59's limits are .0303, .0197, .0173, .0168, and the differences go in both directions. They come from E59's explicit terms: $A(u)$ (with $\Delta g,\Delta d,\Delta S$) and the quartic-cosine $\phi_b'''$ term, not "non-Gaussian polar Stokes-area tails". Redo against the actual (3). Also, letting σ → ∞ just rephrases the second-moment question (E59 §1). |
| §2 orientation split $B_1=\frac23B_{1,\perp}+\frac13B_{1,\parallel}$ | 🟢 by SO(3) invariance. The cold values $-1/12$ and $+1/6$ are E59's $A(u)$ at the two ends ($A\approx(3u^2-1)\Delta g$, with $\Delta g\to1/12$). Neon's positive-part-in-θ value at $a=1/6,b=1/12$ is $0.032075$, **exactly** E59 §4's first term $\frac{2}{3\sqrt3}\cdot\frac1{12}$. This is independent agreement. |
| §2 Monte Carlo through the crossover | 🔵. **The most useful new datum in this report:** $B_{1,\perp}\approx-0.09$ and $B_{1,\parallel}\approx+0.18$ persist essentially unchanged from β = 1 to 3 (L = 4, 8), so the cold-limit orientation structure survives the crossover at these sizes. This is direct support for E59's "common orientation" next test. Upward bias from taking positive parts of noisy estimates applies to the last column. |
| §3 embedded XY | 🟢 as structure: the conditional XY representation, Thomson upper bound $\Upsilon_{\rm XY}\le C_{\rm eff}$, Jensen, and the periodic-lift identity. 🔵 for the table. The observation that $\bar C_{\rm eff}(L,L)$ alone carries most of the logarithmic running (−.0393 against −.0430 from L = 4 to 6 at β = 10) is interesting: in this picture the O(3) running lives in the out-of-plane "conductance" rather than in XY vortices. |
| §4 proposed bottleneck | See the correction below. |

## Correction: the susceptibility comparison controls the wrong half

The dangerous term is $B_{1,\parallel}\approx2\Delta g$, i.e. the **increase** of transverse fluctuation on widening ($A(1)=2\Delta g-\Delta d-\Delta S$).

The proposed monotonicity "magnetization density decreases on widening",
$$\langle|M|^2\rangle_{2L,L}/(2L^2)^2\le\langle|M|^2\rangle_{L,L}/(L^2)^2,$$
says $\Delta g\ge0$. That is a **lower** bound: it yields $B_{1,\perp}\le0$, the favorable half. Bounding $B_{1,\parallel}\le c_2$ needs an **upper** bound on the increase, a non-perturbative version of E59 §4's $\Delta g\le1/12+1/(24L^2)$. A one-sided magnetization comparison cannot provide that.

Also, with SO(3) invariance, $E_\theta[(\Delta v)_+]$ is only useful if a proof delivers bounds orientation by orientation. Otherwise $B_1$ itself is the sharper target.

## Suggested next steps for Neon

1. Read E56–E59 in full (the file sent to the user) and redo §1 against E59 (3).
2. **Two-sided control of $\Delta g$ through the crossover.** Measure the orientation-resolved transverse fluctuation increase directly (Monte Carlo at L = 4, 8, 16, β = 1–4), then look for a non-perturbative upper bound. Natural tools: reflection positivity for the half-box $\langle M_AM_B\rangle$, or the embedded-XY conductance.
3. Scripts, still. None of reports 1–13 is reproducible from the repo.
