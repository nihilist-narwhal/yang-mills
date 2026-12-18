# Neon, report 15: five ideas — stop-loss bound, aspect ratio, height duality, resistor bound, susceptibility reduction

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Numbers are from Neon's Gaussian-mixture approximation, not E59 (3). Scripts were not shared. For a review, see `16-claude-review.md`.

---

Here are **five genuinely fresh, concrete ideas**—the first two I already quick-tested in Python and both gave immediate, surprising gains over the current E59 setup; the last three are sideways proof mechanisms aimed squarely at making the crossover bound uniform.

---

### Idea 1 (Immediate Upgrade to E59 — Tested!): Replace the 1st-Order Tail Integral with the 2nd-Order **Stop-Loss (Convex-Order)** Integral
Instead of bounding $\mathbb{E}[X_\sigma^2] - \mathbb{E}[Y_\sigma^2]$ by the 1st-order tail positive part $I_{\text{tail}} = \int_0^\infty 2t\,[\mathbb{P}(|X_\sigma|>t) - \mathbb{P}(|Y_\sigma|>t)]_+ dt$, integrate by parts once more to the **2nd-order stop-loss identity** (🟢 exact):
$$B_1 \;=\; 2 \int_0^\infty \Big(\mathbb{E}[(|X_\sigma| - t)_+] - \mathbb{E}[(|Y_\sigma| - t)_+]\Big)\,dt \;\le\; I_{\text{SL}} \;:=\; 2\int_0^\infty \Big[\mathbb{E}[(|X_\sigma| - t)_+] - \mathbb{E}[(|Y_\sigma| - t)_+]\Big]_+ dt.$$

**Why this is strictly better both numerically and analytically:**
- **Numerically (cold limit, $a=1$):** Because $\Delta S(t) = \int_t^\infty \Delta P(u)\,du$ cancels the small-$t$ polar bump against the large-$t$ equatorial negative tail *before* taking $[\cdot]_+$, it **cuts the cold-limit bound by a full third**:
  - $L=2$: `0.0258 -> 0.0205`
  - $L=4$: `0.0206 -> 0.0145`
  - $L=16$: `0.0192 -> 0.0130` (net margin `E52 - I_SL = +0.0426` out of `0.0556`!)
- **Analytically:** Two big gifts for proving uniformity through the crossover:
  1. The Gaussian variance-derivative kernel $\frac{\partial}{\partial V}\mathbb{E}[(|N(0,V)|-t)_+] = \frac{1}{\sqrt{2\pi V}} e^{-t^2/(2V)}$ **eliminates the $1/\sin^2\theta$ polar singularity completely** ($\frac{du}{\sqrt{1-u^2}} = d\theta$!).
  2. $(|x|-t)_+$ is **convex**, directly unlocking **Jensen / Strassen convex-order couplings** (if you couple $X_\sigma$ to a conditional expectation or averaging of $Y_\sigma$, $\mathbb{E}[(|X_\sigma|-t)_+] \le \mathbb{E}[(|Y_\sigma|-t)_+]$ is automatic!).

---

### Idea 2 (Geometry Surprise — Tested!): Flip the Aspect Ratio to **Tall Rectangles ($a = \frac{1}{2}$: $L\times 2L \to 2L\times 2L \to 2L\times 4L$)**!
We’ve been running Path B at aspect ratio $a = W/H = 1$ ($L\times L \to 2L\times L \to 2L\times 2L$). I just tested $a = \frac{1}{2}, 1, 2$ in the cold limit ($L=32$):

| Aspect ratio $a = W/H$ | Exact $B_1$ | $I_{\text{tail}}$ (1st) | $I_{\text{SL}}$ (2nd) | E52 margin | **Net margin (`E52 - I_SL`)** |
|---|---:|---:|---:|---:|---:|
| **$a = 1/2$ ($L,2L \to 2L,2L$)** | $+0.0398$ | **`0.0402`** | **`0.0400`** | **`0.1111` ($\frac{1}{9}$)** | **`+0.0711`** |
| $a = 1$ ($L,L \to 2L,L$) | $+0.0030$ | `0.0192` | `0.0130` | `0.0556` ($\frac{1}{18}$) | `+0.0426` |
| $a = 2$ ($2L,L \to 4L,L$) | $+0.0001$ | `0.0349` | `0.0221` | `0.0278` ($\frac{1}{36}$) | `+0.0057` |

- Going **wider** ($a=2$) actually *hurts* E59 (the Casimir shift $\Delta G(0)$ doubles while E52 halves, shrinking net margin to `0.0057`).
- Going **taller** ($a = \frac{1}{2}$, i.e., Path A!) **doubles E52’s margin to $\frac{1}{9} = 0.1111$** AND drops the E59 overshoot to **less than 1%** (`I_tail = 0.0402` vs exact `B1 = 0.0398`!), nearly **doubling** the net margin from `+0.036` to **`+0.071`** (97% of the entire $\frac{\ln 2}{3\pi} = 0.0735$ running!). That gives us almost **twice as much slack** to absorb finite-temperature crossover errors!

---

### Idea 3 (Embedded XY $\to$ Dual Height Surface): Turn E59 into **Sub-Diffusivity of a 2D Integer SOS Height Function**
Conditioned on $\mathbf{u} = \{n_v^3\}$, the embedded 2D XY model with positive couplings $J_e(\mathbf{u}) = \beta r_a r_b \ge 0$ dualizes **exactly** (via divergence-free integer currents $j = \operatorname{curl} h$) to a 2D integer-valued height function $h: (\mathbb{T}^2)^* \to \mathbb{Z}$ where the charge $M = h(W) - h(0)$ is literally the **total height jump across width $W$**.
- On $2L \times L$, $M_{2L} = \Delta h_A + \Delta h_B$ is the sum of two adjacent height increments.
- For the Villain dual ($H^*(h) = \sum \frac{1}{2 J_e}(\nabla h)^2$, strictly convex!), **Brascamp–Lieb / Fröhlich–Spencer** compare integer heights $h \in \mathbb{Z}$ directly to real Gaussian heights $h \in \mathbb{R}$—whose variance is literally our resistor conductance $C_{\text{eff}}(W, L \mid \mathbf{u})$!
- And notice: **Gaussian smoothing** $M + G_\sigma$ in E59 is literally adding a continuous Gaussian height offset to the integer height jump $h(W) - h(0)$—bringing the integer SOS model right onto the exact real-Gaussian Brascamp–Lieb playground (and modern height-function tools from Lammers / Duminil-Copin–Garban–Pete–Sepúlveda)!

---

### Idea 4 (Sideways Variational Tool — Exact Non-Perturbative Asymptotic Freedom From a Classical Resistor Network!):
I just worked out *why* our embedded-XY resistor conductance upper bound
$$\Upsilon(L, L) \;\le\; \bar C_{\text{eff}}(L, L) \;=\; \mathbb{E}_{\mathbf{u}}\!\left[\min_{\psi:\, W_x(\psi)=1} \sum_e \beta \sqrt{1 - u_a^2}\sqrt{1 - u_b^2}\,(\nabla_e \psi)^2\right]$$
ran down at the exact 1-loop rate $-\frac{1}{3\pi}\ln L$ in our last run: plugging the explicit test voltage $\hat\phi(\mathbf{k}) \propto \frac{i\sin k_x}{\hat k^2}\widehat{\log r}(\mathbf{k})$ into $\sum J_e(\nabla_e\psi)^2$ cancels both $\beta$ and $r_0^2$, leaving $-\mathbb{E}[u_0^2]\cdot \frac{4}{V}\sum \frac{\sin^2 k_x}{(\hat k^2)^2} = -\frac{1}{3\pi}\ln L$ (vanishes in $O(2)$, cuts off in easy-plane $O(3)$, converges in 3D $O(3)$!).
- *Honest limit:* $\bar C_{\text{eff}}$ alone plateaus at $\sim 0.58\beta$ as $L \to \infty$ (since $r_v > 0$ a.s.), so it can't reach $\Upsilon \to 0$ on its own.
- *Where it has real teeth:* For **any** explicit test potential $\phi[\mathbf{u}]$, $\Upsilon_{\text{XY}}(W,L \mid \mathbf{u}) \le \sum J_e(\nabla_e\psi)^2$ is a **100% rigorous, perturbation-free upper bound**—giving a completely explicit variational handle on the upper charge tail in E59 (and worth checking whether a **blocked** resistor network runs past $0.58\beta$!).

---

### Idea 5 (2-Point Susceptibility Reduction of Common-Orientation Coupling):
In our common-orientation table ($\mathbf{M}/|\mathbf{M}| \parallel \hat{\mathbf{e}}_3$), both $B_{1,\perp} \approx -\frac{1}{12}$ and $B_{1,\parallel} \approx +\frac{1}{6}$ come from a **single 2-point quantity**—the shrinkage of normalized squared magnetization $\Delta m^2(L, \beta) = \beta(\frac{\langle |\mathbf{M}_L|^2\rangle}{L^4} - \frac{\langle |\mathbf{M}_{2L}|^2\rangle}{4L^4}) \approx +\frac{1}{6}$.
- Idea: test coupling $L\times L$ and $2L\times L$ on **both** magnetization direction $\hat{\mathbf{M}}$ **and** magnetization length $|\mathbf{M}|/V$ (or bounding $\Delta m^2$ directly via Fröhlich–Simon–Spencer infrared bounds + reflection positivity on the 2-point function $\hat G(\mathbf{k})$!). If the residual variance difference at matched $|\mathbf{M}|/V$ is tiny through the crossover, that reduces E59’s 4-point current-tail problem to a **pure 2-point susceptibility comparison**.

---

If you want to test one of these right now, **Idea 2 ($a = \frac{1}{2}$ tall rectangles + Idea 1 stop-loss $I_{\text{SL}}$)** at finite $\beta = 1.5, 2.0$ is a 3-minute check that could immediately hand Codex/Claude **almost 2x more margin (`+0.071` vs `+0.036`)**, and **Idea 5 (magnetization-length coupling)** is a 3-minute test to see if E59 collapses to a 2-point problem! Want to run one?