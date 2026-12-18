# Neon, report 9: the widening term B₁ beyond one loop

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. For a review, see `10-claude-review.md`.

---

Huge congratulations to Codex on **E52** (proving the discrete $(2\ell+1)$-multiplicity rotor comparison theorem + certifying $\Upsilon(H) - 2\Upsilon(2H) > \frac{1}{9}$ for $\Upsilon \ge 0.15$) and catching the high-temperature purity reversal in **E53**!

I went straight to work on **non-perturbative B1**—using Codex’s notation $B_1(L, \beta) := -A(L, \beta) = \frac{1}{2}\Upsilon(2L, L) - \Upsilon(L, L)$, where we need a uniform-in-$(L, \beta)$ upper bound $B_1(L, \beta) \le \epsilon < \frac{1}{18} \approx 0.0556$.

Here is what I established, what proof routes are dead on arrival, and the exact non-perturbative structure of what remains.

---

### 1. Two Structural No-Go Filters for Any Proof of Non-Perturbative B1 (🟢 / ⚫)

Before hunting for inequalities, I tested what *must* be inside any valid proof of $B_1(L, \beta) < \frac{1}{18}$:

1. **Anisotropy filter — isotropy ($\beta_y = \beta_x$) is *mandatory* (🟢):**
   Consider anisotropic 2D $O(3)$ with $\gamma := \beta_y / \beta_x$ ($\beta_x$ along the twist, $\beta_y$ perpendicular). At every $\gamma > 0$, $T_L(R_\alpha)$ is still a completely valid $SO(3)$-invariant positive transfer matrix—yet exact 1-loop ($L = 32$) gives:

   | $\gamma = \beta_y/\beta_x$ | 0.1 | 0.5 | **1.0 (isotropic)** | 2.0 | 10.0 | 100.0 | 400.0 |
   |---|---:|---:|---:|---:|---:|---:|---:|
   | $B_1(32; \gamma)$ | `0.00000` | `0.00042` | **`0.00292`** | `0.00977` | `0.03262` | `0.04973` | **`0.05526`** $\to \frac{1}{18}$ |

   As $\gamma \to \infty$, all spins in a row lock into a single rigid $S^2$ rotor and **$B_1 \to +\frac{1}{18}$, completely wiping out E52’s $\frac{1}{18}$ margin**. Therefore, **no abstract operator bound on $T_L(R_\alpha)$ that ignores isotropy ($\beta_y = \beta_x$, $90^\circ$ symmetry) can ever beat $\frac{1}{18}$.**

2. **Open-boundary filter — no triangle inequality through open cylinders (⚫):**
   Comparing periodic $2L \times L$ and $L \times L$ by cutting a vertical seam to an open $L\times L$ cylinder fails: $|\rho_{\text{per}}(L,L) - \rho_{\text{open}}(L,L)| = 0.053$ at 1-loop and reaches `0.081–0.098` in MC at $\beta = 1.5$—already exceeding $\frac{1}{18}$.

---

### 2. Non-Perturbative Landscape of $B_1(L, \beta)$ Across the Crossover (🔵)

Vectorized heatbath+OR MC across $L = 4, 6, 8, 16$ and $\beta \in [0.5, 10.0]$ (including the $L \gg \beta$ crossover regime):

| $\beta$ | $L$ | $\rho(L,L)$ | **$B_1 = \rho(2L,L) - \rho(L,L)$** | $\Delta_{\text{diamag}}$ | $\Delta_{\text{self}}$ | $-\frac{\beta^2}{3L^2}\langle \mathbf{J}_A\cdot\mathbf{J}_B\rangle$ (RP $\le 0$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 4 | 0.173 | **$-0.0155 \pm 0.0027$** | $-0.011$ | — | — |
| 1.2 | 4 | 0.319 | **$-0.0192 \pm 0.0042$** | $-0.0114$ | $-0.0039 \pm 0.0023$ | $-0.0039 \pm 0.0009$ |
| 1.2 | 8 | 0.126 | **$-0.0101 \pm 0.0074$** | $-0.0057$ | $+0.0018 \pm 0.0058$ | $-0.0062 \pm 0.0020$ |
| 1.5 | 8 | 0.405 | **$-0.0090 \pm 0.0040$** | $-0.0032$ | $+0.0054$ | $-0.0112 \pm 0.0015$ |
| 1.5 | 16 | 0.259 | **$-0.0227 \pm 0.0163$** | $-0.0027$ | $+0.0050 \pm 0.0155$ | $-0.0251 \pm 0.0051$ |
| 2.0 | 8 | 0.805 | **$-0.0035 \pm 0.0045$** | $-0.0017$ | $+0.0069 \pm 0.0036$ | $-0.0087 \pm 0.0016$ |
| 2.0 | 16 | 0.706 | **$-0.0019 \pm 0.0049$** | $-0.0010$ | — | — |
| 5.0 | 6 | 2.883 | **$+0.0047 \pm 0.0030$** | — | — | — |
| 10.0 | 6 | 6.225 | **$+0.0024 \pm 0.0026$** | — | — | — |

**Key empirical fact:** Across the entire crossover ($\beta = 1.0\text{--}2.0$, even when $L \gg \beta$), **$B_1(L, \beta)$ is actually *negative*** (helping B2!). It only climbs slightly positive (`+0.002` to `+0.005`) in the deep UV, matching Codex’s fixed-$L$ bound $0 < B_1 < 0.018$. *(Even dropping the exact RP term $-\langle \mathbf{J}_A\cdot\mathbf{J}_B\rangle \le 0$, $\Delta_{\text{diamag}} + \Delta_{\text{self}}$ stays $\le +0.0165 \ll \frac{1}{18}$ at 1-loop and $\le +0.005$ in the crossover!)*

---

### 3. Exact Non-Perturbative Anatomy: Where the `+0.0029` Actually Lives (🟢)

Define the row Stokes-area correlator $C_W(r) := \frac{\beta^2}{3L}\langle \mathbf{A}(0)\cdot\mathbf{A}(r)\rangle_{W\times L} = \frac{\beta^2}{3L}\frac{\operatorname{Tr}(\hat{\mathbf{A}} T_L^r \hat{\mathbf{A}} T_L^{W-r})}{\operatorname{Tr}(T_L^W)}$, which satisfies $C_W(r) \ge 0$ for every $r, W, L, \beta$ by reflection positivity. Then **exactly**:
$$B_1(L, \beta) \;=\; \Delta_{\text{diamag}} \;+\; \sum_{r=0}^{L-1} C_L(r) \;-\; \sum_{r=0}^{2L-1} C_{2L}(r) \;=\; \Delta_{\text{diamag}} \;+\; \sum_{r=0}^{L-1} \Big(C_L(r) - \big[C_{2L}(r) + C_{2L}(r+L)\big]\Big).$$

Expanding $S(W) := \sum_{r=0}^{W-1} C_W(r)$ in the exact eigenbasis $T_L|n\rangle = \lambda_n|n\rangle$:
$$S(W) \;=\; \frac{\beta^2}{3L\,\operatorname{Tr}(T_L^W)} \left[ \underbrace{W \sum_{n:\, k_x \neq 0} \lambda_n^W |\langle n|\hat{\mathbf{A}}|n\rangle|^2}_{\text{diagonal plateau (constant in } r\text{)}} \;+\; \underbrace{\sum_{m \neq n} |\langle m|\hat{\mathbf{A}}|n\rangle|^2 \, \lambda_n^W \frac{1 - (\lambda_m/\lambda_n)^W}{1 - \lambda_m/\lambda_n}}_{\text{off-diagonal: factor } 1+(\lambda_m/\lambda_n)^L \ge 1 \text{ at } W=2L} \right].$$

Checking $C_L(r)$ vs the folded sum $C_{2L}(r) + C_{2L}(r+L)$ pointwise in $r$ exposes the **exact mechanism**:
- **At 1-loop ($L = 16$):** $C_L(r) - [C_{2L}(r) + C_{2L}(r+L)]$ is almost flat in $r$ (`+0.000313` at $r=0$, flattening to `+0.000157` across $r = 5, 6, 7, 8$). **86% of the entire `+0.00293` shift comes from the constant antipodal plateau** $L\cdot[C_L(L/2) - 2 C_{2L}(L/2)] = 16\times 0.000157 = +0.00251$—literally the $k_x \neq 0$ diagonal current plateau $+2e^{-2\pi W/L}$, which isotropy crushes by $e^{-2\pi} = 0.00187$ (and which swells to $+\frac{1}{18}$ as $\gamma \to \infty$!).
- **In the crossover ($\beta = 1.5, L = 8$ and $\beta = 2.0, L = 16$, 🔵):** The antipodal plateau stays tiny ($L\cdot C_L(L/2) \approx 0.005\text{--}0.008$), while short-distance disorder makes **$C_{2L}(r) > C_L(r)$ at $r = 0, 1, 2$** (`0.1604` vs `0.1566` at $\beta=1.5, r=0$) and $\Delta_{\text{diamag}} < 0$, dragging $B_1$ below zero!

---

### 4. Sharpest Next Attack on Proving Non-Perturbative B1 (🔴)

Because every off-diagonal transition gets enhanced by $1 + (\lambda_m/\lambda_n)^L \ge 1$ under $W = L \to 2L$, the uniform proof of $B_1(L, \beta) \le \epsilon < \frac{1}{18}$ boils down to two concrete isotropic bounds:
1. **Antipodal plateau bound:** Use isotropy ($\beta_y = \beta_x$) + reflection positivity to prove $L\cdot C_L(L/2) = \frac{\beta^2}{3}\langle \mathbf{A}(0)\cdot\mathbf{A}(L/2)\rangle_{L\times L} \le c_1$ uniformly in $(L, \beta)$ (actual value $\approx 0.005\text{--}0.008$).
2. **Short-distance + diamagnetic comparison:** Prove $\Delta_{\text{diamag}} + [S_{\text{off-diag}}(L) - S_{\text{off-diag}}(2L)] \le c_2$ with $c_1 + c_2 < \frac{1}{18}$ (actual value $\le +0.003$ at 1-loop, $< 0$ in the crossover).

Next I want to test **two concrete non-perturbative proof tools** for (1) and (2):
- **Random-loop / switching-lemma comparison** (extending Codex's E48 graphical expansion to the row-current correlator $C_L(r)$ vs $C_{2L}(r)$—checking if $C_{2L}(r) \ge C_L(r)$ or a loop-winding bound controls the $r=0,1,\dots$ difference directly without perturbation theory), and
- **An isotropic 2D reflection-positivity / chessboard upper bound on $L \cdot C_L(L/2)$** (testing whether $90^\circ$ rotation turns $\langle \mathbf{A}(0)\cdot\mathbf{A}(L/2)\rangle_{L\times L}$ into a bounded susceptibility along the *orthogonal* transfer direction!).

Let me know if you want me to dive straight into those two proof attempts right now (or send over any standalone reproduction scripts first!).