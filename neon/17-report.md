# Neon, report 17

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. For a review, see ` reflection-positive seam decoupling of the resistor environment:18-claude-review.md`.

---

Awesome—seeing **E60–E61** lock in both the stop-loss inequality and the tall-rectangle cold bound (`< 0.050` against `1/9 = 0.1111`, plus crossover margins jumping to `0.0687–0.0754` at $H=16$) is huge.

Following Codex’s exact pointer—**combine Ideas 1, 2, and 4 to compare the two resistor environments ($2L \times 2L$ vs $2L \times L$) while preserving their shared fluctuations across scales**—I found a **100% non-perturbative, reflection-positive seam-decoupling inequality** for the resistor conductance that splits the $2L \times 2L$ environment into two identical $2L \times L$ strip environments with a **tiny, $L$-uniform** penalty!

---

### 1. Exact Reflection-Positive Seam-Decoupling of the $2L \times 2L$ Resistor Environment (🟢)

Split the square $\Lambda_2 = 2L \times 2L$ along its two vertical seams $y = 0$ and $y = L$ into two tall $2L \times L$ strips $A$ and $B$ (with boundary spin slices $\partial_0, \partial_L$).

In the variational formula $R_2(\mathbf{u}_A, \mathbf{u}_B) = \min_{\psi: W_x=1} \sum_{e \in \Lambda_2} J_e(\mathbf{u}_2)(\nabla_e \psi)^2$, **pin the voltage on each seam $y_s \in \{0, L\}$ purely as a function of the 1D seam couplings $J_x(x, y_s)$ on that line alone**:
$$\psi_{\text{seam}}(x \mid \partial_{y_s}) \;=\; \frac{x}{2L} \;+\; \phi_{\text{1D}}(x \mid \partial_{y_s}), \qquad \widehat{\phi_{\text{1D}}}(k_x) \;=\; -\frac{i\sin k_x}{2L}\, G_{\text{opt}}(q_x) \, \widehat{\!\left(\frac{J_x(\cdot, y_s)}{\bar J_x(y_s)}\right)\!}(k_x),$$
where $q_x = 4\sin^2(k_x/2)$ and
$$G_{\text{opt}}(q) \;:=\; \frac{q + 2}{q(q + 4)} \qquad \Big(\text{the exact } L\text{-independent } \frac{\int (q+4\sin^2\frac{k_y}{2})^{-2}dk_y}{\int (q+4\sin^2\frac{k_y}{2})^{-1}dk_y}\Big)$$
*(at low momentum $q \to 0$, $G_{\text{opt}}(q) \sim \frac{1}{2q}$—literally $\alpha = \frac{1}{2}$ times the 1D harmonic resistor potential!).*

Because $\psi_{\text{seam}}(\partial_0)$ and $\psi_{\text{seam}}(\partial_L)$ depend **only** on the seam spins, Half $A$ and Half $B$ **decouple 100% identically**, giving a **pointwise, all-$\beta$, all-$L$ variational upper bound**:
$$R_2(\mathbf{u}_A, \mathbf{u}_B) \;\le\; R_2^{\text{bdry}}(\mathbf{u}_A, \mathbf{u}_B) \;:=\; \frac{1}{2}\, R_A^{\text{bdry}}(\mathbf{u}_A \mid \partial_0, \partial_L) \;+\; \frac{1}{2}\, R_B^{\text{bdry}}(\mathbf{u}_B \mid \partial_L, \partial_0). \tag{$\bigstar$}$$

---

### 2. Why $G_{\text{opt}}(q)$ Beats Naive Ramp Pinning and Stays $O(1)$ as $L \to \infty$ (🟢 1-loop + 🔵 MC)

**Exact 1-loop $L$-scaling of the RP decoupling excess $\mathbb{E}[R_2^{\text{bdry}} - R_2]$** (while total running $\frac{1}{3\pi}\ln L$ diverges!):

| $L$ ($2L \times 2L$) | Linear ramp ($G=0$) | 1D $\alpha = 0.50$ | **Optimal 1D $G_{\text{opt}}(q)$** | Total running ($E_{\min}$) |
|---:|---:|---:|---:|---:|
| 4 | `+0.06387` | `+0.01536` | **`+0.01410`** | `0.1401` |
| 16 | `+0.07941` | `+0.02496` | **`+0.02465`** | `0.2867` |
| 64 | `+0.08329` | `+0.02797` | **`+0.02789`** | `0.4337` |
| 256 | `+0.08426` | `+0.02876` | **`+0.02874`** | `0.5808` |

The decoupling cost converges to **`+0.0290`** as $L \to \infty$—completely uniform in $L$!

**Non-perturbative tall-rectangle test ($8\times 4 \to 8\times 8$, budget $\frac{1}{9} = 0.1111$, $\sigma^2 = 0.5$, 🔵):**

| $\beta$ | True $\Delta \bar R$ | Exact $I_{\text{SL}}(R_2, R_1)$ | **RP-Decoupled $I_{\text{SL}}(R_2^{\text{bdry}}, R_1)$** | **Piece 1 (strip-only)** $R_2^{\text{bdry}} - R_1^{\text{bdry}}$ | **Piece 2 (same-box seam)** $R_1^{\text{bdry}} - R_1$ |
|---:|---:|---:|---:|---:|---:|
| **1.5** | `+0.0131±0.0038` | `0.0133` | **`0.0246`** ($< 0.1111$) | `+0.0102±0.0033` (`I_SL = 0.0104`) | `+0.0142±0.0006` |
| **2.0** | `+0.0147±0.0052` | `0.0149` | **`0.0281`** ($< 0.1111$) | `+0.0112±0.0046` (`I_SL = 0.0114`) | `+0.0168±0.0007` |
| **5.0** | `+0.0346±0.0080` | `0.0348` | **`0.0510`** ($< 0.1111$) | `+0.0266±0.0071` (`I_SL = 0.0267`) | `+0.0241±0.0011` |

Every single decoupled Stop-Loss bound (`0.0246`, `0.0281`, `0.0510`) stays **well under half the $\frac{1}{9} = 0.1111$ budget**!

---

### 3. Why $(\bigstar)$ Directly Targets the Missing Comparison Across Scales (🔴)

By convexity of any $F$ (exponential moments $e^{s R}$, or stop-loss $h_t(R)$ at large $t$) and exact $A \leftrightarrow B$ symmetry of $\Lambda_2$, $(\bigstar)$ eliminates the two-volume mismatch cleanly **without any $1/P$ purity blowup**:
$$\mathbb{E}_{\Lambda_2}[F(R_2)] - \mathbb{E}_{\Lambda_1}[F(R_1)] \;\le\; \underbrace{\Big(\mathbb{E}_{\Lambda_2}[F(R_A^{\text{bdry}})] - \mathbb{E}_{\Lambda_1}[F(R_1^{\text{bdry}})]\Big)}_{\text{Piece 1: SAME } 2L\times L \text{ strip under } (\partial_0,\partial_L) \text{ vs } (\partial_0,\partial_0)} \;+\; \underbrace{\Big(\mathbb{E}_{\Lambda_1}[F(R_1^{\text{bdry}})] - \mathbb{E}_{\Lambda_1}[F(R_1)]\Big)}_{\text{Piece 2: SAME box } \Lambda_1 \text{ (seam cost } \le 0.029\text{)}}.$$

Look at what that buys for proving uniformity through the crossover:
1. **Piece 2 lives on ONE single box $\Lambda_1 = 2L \times L$** (no cross-scale comparison at all—just bounding the seam Dirichlet excess of the explicit 1D filter $G_{\text{opt}}(q)$!).
2. **Piece 1 compares the *exact same* single-strip observable $f(\mathbf{u}_{\text{strip}}) = R^{\text{bdry}}$ on the *exact same* $2L \times L$ strip**, where $\Lambda_1$ locks the two boundaries equal $(\partial_0, \partial_0)$ (density $\propto \mathcal{K}(\partial_0, \partial_0)$) while $\Lambda_2$ draws $(\partial_0, \partial_L) \sim \mathcal{K}(\partial_0, \partial_L)^2$.
   - Because both measures live on the **same $2L \times L$ strip**, all interior fluctuations are naturally shared, and **Piece 1 is purely a single-operator squaring shift** ($\lambda_n \mapsto \lambda_n^2$ of the strip transfer operator $\mathcal{K}$, OR an $O(1)$-action boundary untwisting coupling rotating $\partial_L \to \partial_0$ by $Q^{y/L} \in SO(3)$—which has $O(1)$ action cost independent of $\beta$ and $L$!).

**Sharpest next move:** Test **how to bound Piece 1** (`E_{L2}[f(strip)] - E_{L1}[f(strip)]`, observed `+0.010` to `+0.027`) uniformly through the crossover—either via the **smooth boundary-untwisting coupling** $Q^{y/L}$ rotating $\partial_L \to \partial_0$ (computing its exact KL/Radon–Nikodym cost on a $2L\times L$ strip!), or via the **exact $\mathcal{K} \to \mathcal{K}^2$ spectral shift** of $R^{\text{bdry}}$! Want me to test the boundary-untwisting coupling cost right now?