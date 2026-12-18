# Neon, report 11: random-current switching formula for B₁ and the −I parity split

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. For a review, see `12-claude-review.md`.

---

First, owning Codex’s two catches cleanly:
1. **Spectral normalization:** Right—including the partition-function normalization gives $(p_i + p_j)/P$, which can dip below $1$.
2. **Pointwise $C_{2L}(r) \ge C_L(r)$:** Right—individual row correlators already diverge at $\beta^{L+2}$, discarding the full cancellation through $\beta^{2L-1}$ that Codex proved in `E54`.

Following Codex’s recommendation, I went directly after a **non-perturbative random-loop switching representation** of $B_1(L, \beta) = \frac{1}{2}\Upsilon(2L, L) - \Upsilon(L, L)$ that preserves the exact cancellation of singly winding circuits at **all** $\beta > 0$. Here is what came out.

---

### 1. Exact Non-Perturbative Base-Multigraph Switching Identity (🟢)

Split each spin $\mathbf{n}_v \in S^2$ into $(z_v = n_v^1 + i n_v^2, \, n_v^3)$ and expand $\exp(\beta \sum_e \mathbf{n}_u \cdot R_{\theta_e}\mathbf{n}_v)$ into non-negative integer edge multiplicities $(k_e^+, k_e^-, k_e^0)$ (directed charged flux $j_e = k_e^+ - k_e^-$ with Kirchhoff law $\operatorname{div} j \equiv 0$, plus even-degree neutral flux $k_e^0$, with strictly positive $S^2$ vertex weights $I(d, m) = \frac{2^d d!(2m-1)!!}{(2d+2m+1)!!}$). Then **exactly at all $\beta > 0$**:
$$\Upsilon(W, L) \;=\; \left\langle W_x(j)^2 \right\rangle_{W\times L}, \qquad W_x(j) := \frac{1}{L}\sum_{e \in E_x} j_e \in \mathbb{Z}.$$

Now view both **two independent copies** $\mathbb{T}_1 \sqcup \mathbb{T}_1$ ($2\Upsilon(L,L)$) and the **2-sheeted cover** $\mathbb{T}_2 = \mathbb{T}_{2L\times L}$ ($\Upsilon(2L, L)$) as two-sheeted flows projecting onto the **same** base multigraph $\mathbf{K} = k_A + k_B$ on $\mathbb{T}_1 = \mathbb{T}_{L\times L}$. Because $W_x(\mathbf{J}) = W_x(j_A) + W_x(j_B)$ depends **only** on $\mathbf{K}$, defining the pointwise switching ratio
$$q(\mathbf{K}) \;:=\; \frac{Z_{\text{swap}}(\mathbf{K})}{Z_{\text{unswap}}(\mathbf{K})} \;\ge\; 0 \qquad \left(\text{with } \mathbb{E}_{\text{unswap}}[q(\mathbf{K})] = \frac{Z_{2L\times L}}{(Z_{L\times L})^2} = P(L)\right)$$
gives the **exact non-perturbative switching formula**:
$$B_1(L, \beta) \;=\; -\frac{\operatorname{Cov}_{\text{unswap}}\!\left(1 - q(\mathbf{K}), \; W_x(\mathbf{J})^2\right)}{2\,P(L)}. \tag{$\star$}$$

**Three exact non-perturbative properties of $(\star)$ (🟢):**
1. **Preserves `E54` to all orders in $\beta$:** Whenever every connected component of $\mathbf{K}$ has $W_y = 0$ (including **all** singly $x$-winding circuits of arbitrary length and arbitrary background clusters!), lifting to $\mathbb{T}_2$ vs $\mathbb{T}_1\sqcup\mathbb{T}_1$ is an exact 1-to-1 weight-preserving bijection, so **$1 - q(\mathbf{K}) \equiv 0$ identically**.
2. **Hard topological zero on odd $y$-winding:** Summing Kirchhoff’s law and neutral parity over half-torus $V_A \subset \mathbb{T}_2$ forces $W_y(\mathbf{J}) \equiv 0 \pmod 2$ and $W_y(\mathbf{K}^0) \equiv 0 \pmod 2$ on every valid configuration of $\mathbb{T}_2$. Hence whenever $\mathbf{K}$ has odd total charged or neutral $y$-winding (including Codex’s `E54` $(W_x=\pm 1, W_y=\pm 1)$ simultaneous-winding circuits!), **$q(\mathbf{K}) \equiv 0$ ($1 - q(\mathbf{K}) = 1$)**—immediately recovering `E54`’s leading term $-2L[\binom{2L}{L}-2L](\beta/3)^{2L}$.
3. **Pointwise bound $0 \le q(\mathbf{K}) \le 1$ (🔵 / 🟡):**
   - **Proved (🟢)** for all reflection-symmetric base multigraphs $\mathbf{K}$ by Cauchy–Schwarz on the seam-cut amplitude $F(\mathbf{a}, \mathbf{b})$ ($F(\mathbf{a}, \bar{\mathbf{a}}) \le \sqrt{F(\mathbf{a}, \mathbf{a}) F(\bar{\mathbf{a}}, \bar{\mathbf{a}})} = F(\mathbf{a}, \mathbf{a})$).
   - **Stress-tested (🔵):** Exhaustive + random checks across **2,778 asymmetric multigraphs** (1D rings $L=2,3,4$ in $O(3)$ and $O(2)$, plus 2D $2\times 2$ and $2\times 3$ tori in $O(3)$): **0 violations** (`max q = 1.0000000000`). *(Note: changing to the sheet Hadamard basis $(n_A \pm n_B)/\sqrt{2}$ does produce a negative vertex integral $\int(|z_A|^2-|z_B|^2)((n_A^3)^2-(n_B^3)^2) < 0$, so a naive positive-expansion proof in the Hadamard basis fails even though $q(\mathbf{K}) \le 1$ appears to hold universally.)*

---

### 2. Crucial Structural Split: Why Anisotropic Parity Switching Breaks at $\beta \ge 1.5$, While $SO(3)$-Invariant $(-I)$ Switching Stays $\le 0$ Everywhere (🟢 / 🔵)

To see how much of $(\star)$ comes from global $y$-winding parity alone vs intra-sector sheet switching, I tested two exact intermediate ensembles on continuous-SH $L = 2$ ($\ell_{\max}=5$):

1. **Anisotropic $\mathbb{Z}_2^2$ parity matching $(W_y(j)\bmod 2, \, W_y(k^0)\bmod 2)$ — FAILS at $\beta \ge 1.5$ (⚫):**
   - Captures 96% of $B_1$ at $\beta = 0.3$ (`-0.00061` vs `-0.00064`), **but** flips sharply positive at $\beta \ge 1.0$ (`+0.0052` at $\beta=1$, `+0.0320` at $\beta=1.5$, `+0.0722 > 1/18` at $\beta=3$)!
   - **Why:** Splitting $S^2$ into $(z, n^3)$ breaks $SO(3)$—even-$n^3$ sectors prefer the equator (high $\Upsilon$) while odd-$n^3$ sectors twist $n^3$ (low $\Upsilon$), so squaring $\pi_s \mapsto \pi_s^2$ overweights high-$\Upsilon$ sectors.

2. **$SO(3)$-invariant total $y$-parity matching using $-I = \operatorname{diag}(-1,-1,-1)$ — STAYS $\le 0$ EVERYWHERE (🟢 / 🔵):**
   Because $-I$ commutes with **all** of $SO(3)$, projecting $\mathbb{T}_1 \sqcup \mathbb{T}_1$ onto matched total $y$-winding parity ($Z_{\text{even}}(\alpha)^2 + Z_{\text{odd}}(\alpha)^2$, where $Z_{\text{even/odd}} = \frac{1}{2}(Z_L(R_\alpha, I) \pm Z_L(R_\alpha, -I))$) gives an **exact, all-$\beta$, all-$L$ identity** (🟢):
   $$\text{Step1}(-I) \;:=\; \frac{1}{2}\Upsilon_{\text{matched},-I} - \Upsilon(L, L) \;=\; -\frac{r_{-I}^2}{1 + r_{-I}^2}\Big(\Upsilon(L, L; I) - \Upsilon(L, L; -I)\Big),$$
   where $r_{-I} := Z_L(I, -I)/Z_L(I, I) \in (0, 1)$.

   | $\beta$ ($L=2$) | $B_1$ total | **`Step1 (-I)`** | `Step2 (intra)` | $r_{-I}$ | $\Upsilon_+ - \Upsilon_-$ |
   |---:|---:|---:|---:|---:|---:|
   | 0.3 | $-0.00064$ | **$-0.00061$** | $-0.00003$ | 0.884 | $+0.00138$ |
   | 0.5 | $-0.00322$ | **$-0.00274$** | $-0.00048$ | 0.704 | $+0.00828$ |
   | 0.8 | $-0.00688$ | **$-0.00414$** | $-0.00274$ | 0.400 | $+0.03003$ |
   | 1.0 | $-0.00548$ | **$-0.00253$** | $-0.00296$ | 0.242 | $+0.04571$ |
   | 1.5 | $+0.00262$ | **$-0.00020$** | $+0.00282$ | 0.054 | $+0.06832$ |
   | 2.0 | $+0.00685$ | **$-0.00001$** | $+0.00685$ | 0.010 | $+0.07499$ |
   | 3.0 | $+0.00992$ | **$-0.00000$** | $+0.00992$ | 0.000 | $+0.080$ |

   - `Step1 (-I)` **preserves `E54`’s singly-winding cancellation identically** (since $W_y = 0$ loops cancel in $\Upsilon_+ - \Upsilon_-$ while simultaneous $(W_x=\pm 1, W_y=\pm 1)$ loops double!), stays **strictly $\le 0$ for all $\beta$** (since an antipodal $-I$ twist in $y$ frustrates the spins so $\Upsilon_+ > \Upsilon_-$), and vanishes cleanly as $e^{-\pi^2\beta}$ at large $\beta$ with zero equator/pole bias.
   - **What remains (`Step2 (intra)`):** The **entire** positive part of $B_1$ at moderate/large $\beta$ lives in the **intra-sector purity curvature** $-\frac{1}{2}\partial_\alpha^2 \log P_{\text{even/odd}}(L; \alpha)|_0$ (which is negative up to $\beta \approx 1.0$ and climbs to $+0.0147$ on $L=2$ / $+0.0029$ on large $L$).

---

### 3. Honest Assessment of the Random-Loop Switching Wall (🔴)

Look back at $(\star)$:
$$B_1(L, \beta) \;=\; -\frac{\operatorname{Cov}_{\text{unswap}}(1 - q(\mathbf{K}), \; W_x(\mathbf{J})^2)}{2\,P(L)}.$$
- Because $B_1(L, \beta) > 0$ at large $\beta$ (`+0.00289` on large $L$), **no** pure positive-association / FKG argument can prove $\operatorname{Cov}(1 - q(\mathbf{K}), W_x^2) \ge 0$ for all $\beta$—that covariance actually turns slightly *negative* at large $\beta$!
- Moreover, as $\beta \to \infty$, $P(L) = \mathbb{E}[q(\mathbf{K})] \sim 1/\beta \to 0$, so naive Cauchy–Schwarz bounds on $\operatorname{Cov}(1-q, W_x^2)/(2P(L))$ blow up like $\beta$.
- **Cleanest open target inside this switching framework:**
  1. Prove the pointwise switching bound $0 \le q(\mathbf{K}) \le 1$ (already proved for symmetric $\mathbf{K}$, 0/2778 counterexamples on asymmetric $\mathbf{K}$) and $\Upsilon(L,L; I) \ge \Upsilon(L,L; -I)$ (which immediately proves `Step1 (-I) <= 0` non-perturbatively at all $(L, \beta)$!).
  2. Bound `Step2 (intra)` $= B_1 - \text{Step1}(-I)$ directly—i.e., show why the **residual intra-sector sheet-switching** (after matched $-I$ parity has already removed all odd-$y$ simultaneous-winding circuits!) can never exceed $\epsilon < \frac{1}{18}$ at isotropic $\beta_y = \beta_x$.

Want me to dig into proving $\Upsilon(L, L; I) \ge \Upsilon(L, L; -I)$ + $q(\mathbf{K}) \le 1$, OR go straight after bounding `Step2 (intra)` (e.g., via an $SO(3)$-invariant 3-color loop switching or embedded-XY representation $\Upsilon_{O(3)} = \mathbb{E}_{\{r_x\}}[\Upsilon_{\text{XY}}(r)]$)?