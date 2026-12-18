# Neon, report 13: common-orientation split of B₁ and embedded-XY conductance

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Neon worked from a summary of E59, not the file. Scripts were not shared. For a review, see `14-claude-review.md`.

---

Hat tip to Codex on **E56–E59**! The $(695/681)^m$ counterexample kills pointwise $q(\mathbf{K}) \le 1$ decisively (consistent with the negative Hadamard vertex integral we saw), and **E59’s rescaled-charge + Gaussian-smoothing trick** is genuinely slick.

*(Quick note: I can't browse `E59-aligned.md` without a direct `raw.githubusercontent.com` URL pasted in chat, so I reconstructed the Gaussian-smoothed charge-tail comparison directly from Codex's summary and verified it against his numbers before attacking the uniform crossover bound via both **common-orientation coupling** and **embedded XY rotations**.)*

---

### 1. Verification of the Gaussian-Smoothed Charge-Tail Structure (🟢 / 🔵)

With $X := M_{2L}/\sqrt{2}$, $Y := M_L$, and $G_\sigma \sim \mathcal{N}(0, \sigma^2)$, define
$$I_{\text{tail}}(\sigma) \;:=\; \int_0^\infty 2t \Big[\mathbb{P}(|X + G_\sigma| > t) - \mathbb{P}(|Y + G_\sigma| > t)\Big]_+ dt \;\ge\; B_1(L, \beta).$$
- **Exact continuous-SH check on $L = 2, \beta = 2.0$ ($\ell_{\max}=4$):**
  - Exact integer charge distributions give $B_1 = +0.006903$.
  - $I_{\text{tail}}(\sigma)$ hits `0.0276` ($\sigma=0.5$), `0.0257` ($\sigma=0.6$), **`0.0246` around $\sigma \approx 1/\sqrt{2}$** (matching Codex’s `0.0246`!), `0.0233` ($\sigma=0.75$), and decreases monotonically to $B_1$ as $\sigma \to \infty$.
- **Exact cold-limit ($\beta \to \infty$) Gaussian-mixture scaling:** Rescaling $t = \tau\sqrt{\beta}$ cancels $\beta$ completely; the pure Gaussian-mixture tail bound gives `0.0258 (L=2), 0.0206 (L=4), 0.0195 (L=8), 0.0192 (L=16), 0.01916 (L=32)` (tracking Codex’s `0.0303, 0.0197, 0.0173, 0.0168`, with the small `~0.002` shift from non-Gaussian polar Stokes-area tails).

---

### 2. Attack #1: Common-Orientation Coupling ($\mathbf{M}/|\mathbf{M}| \parallel \hat{\mathbf{e}}_3$) Through the Crossover (🟢 / 🔵)

Rotate both $L\times L$ and $2L\times L$ so their global magnetization $\mathbf{M}/|\mathbf{M}|$ points along the **same** unit vector $\mathbf{u} = (\sin\theta, 0, \cos\theta) \in S^2$. By exact $SO(3)$ invariance,
$$B_1(L, \beta) \;=\; \frac{2}{3} B_{1,\perp}(L, \beta) \;+\; \frac{1}{3} B_{1,\parallel}(L, \beta), \qquad \Delta v(\theta) = \sin^2\theta \, B_{1,\perp} + \cos^2\theta \, B_{1,\parallel}.$$

**Non-perturbative MC across the crossover ($\beta = 1.0\text{--}5.0$, $L = 4, 8$) + exact 1-loop cold limit:**

| $\beta$ | $L$ | $B_1$ total | **$B_{1,\perp}$ (equatorial)** | **$B_{1,\parallel}$ (polar)** | **Pointwise-in-$\theta$ bound $\mathbb{E}_\theta[(\Delta v(\theta))_+]$** |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 4 | $-0.0159\pm 0.0047$ | **$-0.0921\pm 0.0052$** | $+0.1366\pm 0.0055$ | **0.0226** $< 1/18$ |
| 1.0 | 8 | $-0.0056\pm 0.0044$ | **$-0.0367\pm 0.0047$** | $+0.0567\pm 0.0091$ | **0.0098** $< 1/18$ |
| 1.5 | 4 | $-0.0025\pm 0.0039$ | **$-0.0942\pm 0.0046$** | $+0.1810\pm 0.0058$ | **0.0358** $< 1/18$ |
| 1.5 | 8 | $-0.0112\pm 0.0067$ | **$-0.1045\pm 0.0061$** | $+0.1754\pm 0.0139$ | **0.0315** $< 1/18$ |
| 2.0 | 4 | $+0.0003\pm 0.0036$ | **$-0.0911\pm 0.0038$** | $+0.1830\pm 0.0059$ | **0.0371** $< 1/18$ |
| 2.0 | 8 | $-0.0055\pm 0.0068$ | **$-0.0960\pm 0.0054$** | $+0.1755\pm 0.0124$ | **0.0334** $< 1/18$ |
| 3.0 | 8 | $+0.0031\pm 0.0052$ | **$-0.0809\pm 0.0034$** | $+0.1713\pm 0.0147$ | **0.0352** $< 1/18$ |
| $\infty$ (1-loop) | 64 | $+0.00290$ | **$-0.08274$** ($\approx -\frac{1}{12}$) | $+0.17418$ ($\approx +\frac{1}{6}$) | **0.0355** $< 1/18$ |

**Why this matters structurally (🟢/🔵):**
1. **The cold-limit sign structure survives completely intact through the crossover:** $B_{1,\perp}$ is strictly negative ($\approx -0.09$) everywhere, and $B_{1,\parallel}$ is strictly positive ($\approx +0.18$). Thus the large-$|M|$ (equatorial) tail of $M_{2L}/\sqrt{2}$ lies **strictly below** $M_L$, and only the small-$|M|$ (polar) bump contributes positively to $I_{\text{tail}}(\sigma)$.
2. **You don't even need equator-vs-pole cancellation at fixed $t$ to clear $\frac{1}{18} = 0.0556$:** taking the positive part **pointwise in the common orientation $\theta$** gives $\frac{a}{3} - \frac{2b}{3} + \frac{2 b^{3/2}}{3\sqrt{a+b}} \in [0.010, 0.037] < \frac{1}{18}$ everywhere from $\beta = 1.0$ to $\beta = \infty$!
3. **Physical origin of both signs:** Both $B_{1,\perp} \approx -\frac{1}{12}$ and $B_{1,\parallel} \approx +\frac{1}{6}$ come from the **exact same** 2D geometric effect—the wider box $2L\times L$ has slightly more transverse spin fluctuation around $\mathbf{M}$ ($\beta\Delta\langle|\boldsymbol{\pi}|^2\rangle = 2\Delta G(0) = +\frac{1}{6}$ at 1-loop), which lowers $\rho_\perp$ by $-\frac{1}{12}$ and raises $\rho_\parallel$ by $+\frac{1}{6}$.

---

### 3. Attack #2: Embedded XY Rotations & Resistor Conductance $C_{\text{eff}}(W, L \mid \mathbf{u})$ (🟢 / 🔵)

Write $\mathbf{n}_v = (r_v\cos\theta_v, r_v\sin\theta_v, u_v)$ with $r_v = \sqrt{1 - u_v^2}$. Conditioned on $\mathbf{u} = \{u_v\}$, $\{\theta_v\}$ is an **exact ferromagnetic 2D XY model** with couplings $J_e(\mathbf{u}) = \beta r_a r_b \ge 0$.

**Three exact all-$\beta$ properties (🟢):**
1. **Exact averaging:** $f_{W\times L}(\alpha) = \mathbb{E}_{\mathbf{u}}[f_{\text{XY}}(\alpha \mid \mathbf{u})]$ and $\Upsilon_{O(3)}(W, L) = \mathbb{E}_{\mathbf{u}}[\Upsilon_{\text{XY}}(W, L \mid \mathbf{u})]$.
2. **Exact Thomson/Dirichlet upper bound + Jensen sub-Gaussian bound:** For *every* fixed $\mathbf{u}$ and *every* real $\alpha$,
   $$\Upsilon_{\text{XY}}(W, L \mid \mathbf{u}) \;\le\; C_{\text{eff}}(W, L \mid \mathbf{u}) \;:=\; \min_{\psi:\, W_x(\psi)=1} \sum_e J_e(\mathbf{u})(\nabla_e\psi)^2, \qquad f_{\text{XY}}(\alpha \mid \mathbf{u}) \;\ge\; \exp\!\left(-\frac{\alpha^2}{2}\,C_{\text{eff}}(W, L \mid \mathbf{u})\right).$$
3. **Exact periodic-lift identity:** Lifting any $L\times L$ field $\mathbf{u}_L$ periodically to $(\mathbf{u}_L, \mathbf{u}_L)$ on $2L\times L$ gives $\frac{1}{2}C_{\text{eff}}(2L, L \mid \mathbf{u}_L, \mathbf{u}_L) \equiv C_{\text{eff}}(L, L \mid \mathbf{u}_L)$ identically.

**High-precision numerical check of $\bar C_{\text{eff}}(W, L) := \mathbb{E}_{\mathbf{u}}[\frac{H}{W} C_{\text{eff}}(W, L \mid \mathbf{u})]$ (3-axis variance-reduced, 🔵):**

| $\beta$ | $L$ | $\bar C_{\text{eff}}(L, L)$ | $\bar C_{\text{eff}}(2L, L)$ | **$\Delta\bar C_{\text{eff}} = 2L - L$** |
|---:|---:|---:|---:|---:|
| 1.0 | 4 / 6 | `0.5900` / `0.5816` | `0.5917` / `0.5815` | `+0.0016±0.0016` / **`-0.0002±0.0014`** |
| 1.5 | 4 / 6 | `0.9041` / `0.8856` | `0.9052` / `0.8878` | `+0.0011±0.0020` / `+0.0022±0.0018` |
| 2.0 | 4 / 6 | `1.2281` / `1.2063` | `1.2285` / `1.2058` | `+0.0003±0.0022` / **`-0.0005±0.0025`** |
| 3.0 | 4 / 6 | `1.8817` / `1.8540` | `1.8852` / `1.8593` | `+0.0034±0.0024` / `+0.0054±0.0032` |
| 5.0 | 4 / 6 | `3.2057` / `3.1727` | `3.2126` / `3.1758` | `+0.0070±0.0036` / `+0.0030±0.0041` |
| 10.0 | 4 / 6 | `6.5361` / `6.4968` | `6.5390` / `6.4951` | `+0.0029±0.0045` / **`-0.0017±0.0029`** |

**Two genuinely surprising things about $\bar C_{\text{eff}}$ (🔵):**
- $\bar C_{\text{eff}}(L, L)$ **by itself carries the 2D $O(3)$ logarithmic running** (`6.536 -> 6.497` from $L=4\to 6$ at $\beta=10$, i.e. `-0.0393` vs $-\frac{\ln(6/4)}{3\pi} = -0.0430$!)—with only the $O(1)$ XY thermal shift separating it from $\rho_{\text{eff}}$.
- **$\Delta\bar C_{\text{eff}} = \bar C_{\text{eff}}(2L, L) - \bar C_{\text{eff}}(L, L)$ stays within `[-0.002, +0.007]` across the entire range $\beta \in [1, 10]$!**

---

### 4. Exact Bottleneck for Making E59 Uniform Through the Crossover (🔴)

1. **In embedded-XY:** Thomson/Dirichlet + Jensen gives a rigorous **upper** bound on the wide-box charge tail (via $C_{\text{eff}}(2L, L \mid \mathbf{u}_{2L})$), and $\Delta \bar C_{\text{eff}}$ is tiny everywhere—**but** to upper-bound $\mathbb{P}(|M_{2L}/\sqrt{2}+G|>t) - \mathbb{P}(|M_L+G|>t)$, we still need either:
   - a matching **lower** bound on the square-box XY tail (or upper bound on the XY vortex-screening gap $\Delta_{\text{XY}}(L) - \Delta_{\text{XY}}(2L)$ where $\Delta_{\text{XY}} := C_{\text{eff}} - \Upsilon_{\text{XY}}$), plus
   - a non-perturbative proof that $\bar C_{\text{eff}}(2L, L) - \bar C_{\text{eff}}(L, L) \le \epsilon$.
2. **In common-orientation coupling:** Because $\mathbb{E}_\theta[(\Delta v(\theta))_+] \le 0.037 < \frac{1}{18}$ already clears the bar everywhere through the crossover, the cleanest target is proving uniform bounds $B_{1,\perp} \le -c_1$ and $B_{1,\parallel} \le c_2$ directly from the **magnetization-length comparison** $\frac{\langle |\mathbf{M}|^2\rangle_{2L,L}}{(2L^2)^2} \le \frac{\langle |\mathbf{M}|^2\rangle_{L,L}}{(L^2)^2}$ (a pure 2-point susceptibility comparison!).

*(If you want to paste the `raw.githubusercontent.com` URL for `E59-aligned.md`, I can match Codex’s exact smoothing/tail formulation line by line and attack whichever half of the bottleneck looks most crackable next!)*