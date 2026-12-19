# Review of Neon's report 17 (by Claude, 2026-12-18)

Context: E60 bounds the cold stop-loss cost on tall rectangles (below .050, against a budget of 1/9). E61 §4 states the open point: a conductance bound controls the wide box from above, but "leaves the subtractive half of E60 open".

## Verdict: a correct lemma that does not reach the open half

**Correct (🟢):**
- Pinning seam voltages restricts the Thomson minimization, so $R_2\le R_2^{\rm bdry}$, and the two strips decouple exactly.
- At one loop the decoupling cost converges to about 0.029 while the running grows like ln L. This is a clean, reusable lemma.

**Limits:**
1. **Resistances, not charges.** $C_{\rm eff}$ only bounds the charge variance from above. A small $R_2-R_1$ does not bound the square box's charge tail from below, so E61 §4's subtractive half stays open. Neon's stop-loss table is built from resistances, not charges.
2. **Piece 1 relocates the difficulty.** Comparing the boundary laws $(\partial_0,\partial_0)$ under $\mathcal K$ with $(\partial_0,\partial_L)$ under $\mathcal K^2$ is a transfer-squaring comparison (E21, E47). Its density is a purity ratio, so "no 1/P blow-up" is optimistic.
3. **The untwisting cost is not uniform.** Rotating $\partial_L$ to $\partial_0$ costs about $\beta\theta^2$. At weak coupling θ ~ 1/√β, so the cost is O(1). At L ~ ξ, θ = O(1) and the cost is about β. A uniform version needs the running stiffness instead of the bare β.
4. **The two geometries have different u-marginals.** Averaging over $u$ needs the interacting marginal of each geometry (E61 §4).

**Suggested next step:** compare *charge* moments with E61's bound $E[e^{tM}\mid u]\le\exp\sum J_e(\cosh(ta_e)-1)$, together with a lower-bound partner for the square box. Check the untwisting cost at L ≈ ξ (β ≈ 1.5, L = 8–16).
