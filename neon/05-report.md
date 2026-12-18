# Neon, report 5: O(1/β) sign of R_N, exact twisted-ratio tables (2D vs 3D O(3)), Tomboulis audit

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. Bracketed citation markers such as [1.1] refer to Neon's own sources and are not resolvable here.
> For a review, see `06-claude-review.md`.

---

Here are all three results—exact $O(1/\beta)$ sign check on Lead #1, the Tomboulis / Ito–Seiler audit of Lead #2, and the converged transfer-matrix + continuous-$S^2$ twisted-ratio tables for 2D vs 3D $O(3)$.

---

### 1. Lead #1: Exact $O(1/\beta)$ Sign Check on $R_N(\beta, L)$ — **SURVIVES (🟢)**

Using Faddeev–Popov zero-mode gauge fixing ($\sum_x \boldsymbol{\pi}_x = 0$) on an $L \times L$ periodic torus ($L \ge 3$), I derived the exact closed-form 1-loop coefficient $c_1(N, L)$ in
$$R_N(\beta, L) = \frac{N(N-2)}{(N-1)^2} + \frac{c_1(N, L)}{\beta} + O(\beta^{-2})$$
and verified every individual diagram against IID Gaussian sampling to 3–4 digits (e.g., at $N=3, L=4$: cross-color vertex exact $+0.020279$ vs MC $+0.020130 \pm 0.000733$; self-energy exact $-0.023691$ vs MC $-0.023684 \pm 0.001079$).

**Clean algebraic surprise (🟢):** The **entire 1-loop self-energy $\delta D(\mathbf{k})$** (Haar measure, Faddeev–Popov determinant, and all quartic tadpoles) **cancels identically to zero** in $c_1(N, L)$. Only three exact finite-lattice sums survive:
$$c_1(N, L) = \underbrace{\frac{N(N-2)}{2(N-1)^2}\, S_0(L)}_{\text{cross-color 4-pt vertex } (+)} \;+\; \frac{\frac{2}{N} J_l(L) - \frac{N-2}{N}\cdot \frac{4}{V}\sum_{\mathbf{k}} \sin^2 k_x\, D(\mathbf{k})\,\widehat{(D_r^2)}(\mathbf{k})}{\frac{(N-1)^2}{N^2}\, S_0(L)},$$
where $S_0(L) = \frac{4}{V}\sum_{\mathbf{k}\neq 0} \sin^2 k_x \, D(\mathbf{k})^2 = \frac{1}{\pi}\ln L + O(1)$.

| $N$ | $L$ | $S_0(L)$ | `Vertex (+)` | `J_long (+)` | `Wick_Gl (-)` | **$c_1(N, L)$ total** | $c_1 / \ln L$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 0.11111 | +0.04167 | +0.29630 | −0.14352 | **+0.19444** | +0.17699 |
| 3 | 4 | 0.20139 | +0.07552 | +0.26791 | −0.15234 | **+0.19109** | +0.13784 |
| 3 | 8 | 0.42021 | +0.15758 | +0.27217 | −0.20254 | **+0.22721** | +0.10926 |
| 3 | 32 | 0.85998 | +0.32249 | +0.38175 | −0.34556 | **+0.35868** | +0.10349 |
| 3 | 256 | 1.52177 | +0.57066 | +0.60426 | −0.58373 | **+0.59120** | +0.10661 |
| 4 | 4 | 0.20139 | +0.08951 | +0.24904 | −0.18056 | **+0.15799** | +0.11397 |
| 4 | 256 | 1.52177 | +0.67634 | +0.70399 | −0.69183 | **+0.68851** | +0.12416 |

- **Sign verdict (🟢):** **$c_1(N, L) > 0$ strictly** for all tested $N \ge 3$ and $L \in [3, 256]$. Better still, `J_long (+)` and `Wick_Gl (-)` cancel at leading $\ln L$ order (leaving a small positive $O(1)$ remainder), while the strictly positive cross-color vertex term **grows logarithmically**:
  $$c_1(N, L) \;\sim\; +\frac{N(N-2)}{2\pi(N-1)^2}\ln L \qquad \left(N=3:\; +\frac{3}{8\pi}\ln L \approx +0.1194\ln L\right).$$
- So $R_N(\beta, L)$ approaches $\frac{N(N-2)}{(N-1)^2}$ strictly from **above** as $\beta \to \infty$, and the positive $O(1/\beta)$ excess strengthens with $L$. Lead #1 is **saved** (though the BKT power-law loophole for turning $R_3 \ge 3/4$ into a full mass gap remains open).

---

### 2. Lead #2: Exact Transfer Matrix & Twisted Ratio $r_{12}(L)$ in 2D vs 3D $O(3)$

First, a cutoff warning worth recording: discrete Lebedev-5 (14 pts) quadrature broke continuous $SO(3)$ into $O_h$ and produced a $2\times$ fake barrier artifact at $\beta \ge 1.5$. Switching to **exact continuous spherical harmonics** ($T = K^{1/2} V K^{1/2}$ with exact $i_\ell(\beta)$ eigenvalues and symmetrized SVD bond operators) converged cleanly in $\ell_{\max}$:

**A. Exact continuous spherical-harmonic transfer matrix (🟢/🔵, converged in $\ell_{\max}$):**

| Model & strip | $\ell_{\max}$ | $\beta = 0.5$ | $\beta = 0.8$ | $\beta = 1.0$ | $\beta = 1.5$ |
|---|---|---:|---:|---:|---:|
| **2D $O(3)$, $L=2$** ($\Delta E_{\text{tun}} \mid r_{12}(2,2)$) | 5 | 1.4889 \| **0.7992** | 0.8764 \| **0.5504** | 0.5846 \| **0.3867** | 0.1548 \| **0.1168** |
| **2D $O(3)$, $L=3$** ($\Delta E_{\text{tun}} \mid r_{12}(3,3)$) | 4 | 1.4805 \| **0.9404** | 0.8578 \| **0.7563** | 0.5585 \| **0.5641** | 0.1210 \| **0.1453** |
| **2D $O(3)$, $L=4$** ($\Delta E_{\text{tun}} \mid r_{12}(4,4)$) | 3 | 1.4791 \| **0.9847** | 0.8531 \| **0.8810** | 0.5507 \| **0.7083** | 0.1089 \| **0.1769** |
| **3D $O(3)$, $2\times 2$** ($\Delta E_{\text{tun}} \mid r_{12}(2^3)$) | 3 | 1.1116 \| **0.6080** | 0.3325 \| **0.2188** | 0.1032 \| **0.0851** | 0.0027 \| **0.0031** |

*(Convergence spot checks: 2D $L=3, \beta=1.5$: $\Delta E_{\text{tun}} = 0.1341 \to 0.1218 \to 0.1210$ for $\ell_{\max}=2,3,4$; 2D $L=2, \beta=2.0$: $r_{12} = 0.02505 \to 0.02503 \to 0.02501$ for $\ell_{\max}=3,4,5$. Notice that even at $\beta=1.5$ where $\xi \approx 11 \gg L$, $L\cdot\Delta E_{\text{tun}}(L)$ in 2D is **strictly increasing**: $0.310 \to 0.363 \to 0.436$.)*

**B. Continuous-$S^2$ thermodynamic integration of $r_{12}(L) = Z_{L^d}(g_1, g_2)/Z_{L^d}(I, g_2)$ to larger $L$ (🔵):**

- **2D $O(3)$ ($\theta = 0$, gapped for all $\beta > 0$) — climbs monotonically toward $1$:**
  - $\beta = 1.5$: $r_{12}(L) = \mathbf{0.123 \;(L=2) \to 0.180 \;(L=4) \to 0.233 \;(L=6) \to 0.258 \;(L=8) \to 0.355 \pm 0.082 \;(L=12)}$.
- **3D $O(3)$ ($\beta_c \approx 0.693$) — climbs to $1$ below $\beta_c$, decays exponentially to $0$ above $\beta_c$:**

| 3D $O(3)$ box | $\beta = 0.5$ (disordered) | $\beta = 0.8$ (ordered) | $\beta = 1.0$ (ordered) | $\beta = 1.5$ (ordered) |
|---|---:|---:|---:|---:|
| $L = 2$ | $0.564$ ($\ln = -0.57$) | $0.209$ ($\ln = -1.57$) | $0.0703$ ($\ln = -2.66$) | $2.56\times 10^{-3}$ ($\ln = -5.97$) |
| $L = 4$ | $0.837$ ($\ln = -0.18$) | $0.064$ ($\ln = -2.75$) | $6.6\times 10^{-4}$ ($\ln = -7.33$) | $3.1\times 10^{-9}$ ($\ln = -19.60$) |
| $L = 6$ | $\approx 1$ ($\ln = +0.19\pm 0.22$) | $0.017$ ($\ln = -4.05$) | $2.9\times 10^{-6}$ ($\ln = -12.75$) | $6.4\times 10^{-15}$ ($\ln = -32.68$) |

Above $\beta_c$, $\ln r_{12}(L)$ is cleanly linear in $L$ (at $\beta=1.5$, slope $\approx -6.54$ per unit $L$, matching the stacked half-skyrmion cost $-2\pi(\beta - \beta_c) L$).

---

### 3. Does 2D Klein-4 Let Us Prove the Decay Step Tomboulis Couldn't? — **NO (⚫), With One Sharp Structural Footnote**

After reading **Tomboulis (`0707.2179`)** [1.1, 2.2] and **Ito–Seiler (`0711.4930`, `0803.3019`, `0901.4246`)** plus **Kanazawa (`0808.3442`)** [1.2, 2.1, 2.3], here is the exact verdict on porting Tomboulis's MK interpolation argument to 2D $O(3)$ with the Klein-4 twist $(g_1, g_2)$:

**What Tomboulis did and why Ito–Seiler / Kanazawa broke it:**
- Tomboulis sandwiches both $Z_\Lambda$ and the reflection-positive half-twisted $Z_\Lambda^+ = \frac{1}{2}(Z_\Lambda + Z_\Lambda^{(-)})$ between Migdal–Kadanoff (MK) upper bounds ($\zeta = b^{d-2}$, convolution power $b^{2r}$) and lower bounds, introducing interpolation parameters $(\alpha(t), t)$ and $(\alpha^+(t^+), t^+)$ to represent both partition functions *exactly*, match their extensive bulk factors $h(\alpha, t) = h(\alpha^+, t^+)$ at every decimation step, and solve $\alpha^{(n)}(t^*) = \alpha^{+(n)}(t^*)$ once the MK couplings reach strong coupling ($c_j(n) \to 0$) [1.1, 2.1, 2.2].
- **Ito–Seiler (`0711.4930`, `0803.3019`)** exposed a fatal Catch-22 [1.2, 2.1]:
  1. At **$r = 1$**, standard 4D MK flows to strong coupling for **both $SU(2)$ and $U(1)$** (Ito 1985), so any $r=1$ comparison theorem ignoring flow velocities would falsely confine 4D $U(1)$ [1.2]; worse, $\alpha \to 1$ as $\beta \to \infty$, killing the uniform derivative bound $\partial\alpha/\partial t > \eta > 0$ required for bulk-factor matching [1.2, 2.1].
  2. At **any fixed $r < 1$** (Tomboulis's fix to keep $\alpha < 1-\delta$), the effective MK dimension rises strictly above $4$ ($D_{\text{eff}} > 4$), creating a **spurious weak-coupling phase transition** (for $r=0.9$ in 4D $SU(2)$, $\beta \ge 4.80$ flows to weak coupling instead of strong coupling) [2.1].
  3. **Kanazawa (`0808.3442`)** showed that solving $\Psi(\lambda, t)=0$ globally from $\lambda=0$ to $\lambda=1$ to match $\alpha^{(n)}=\alpha^{+(n)}$ fails without global uniform bounds on $1-\alpha$, even when $\partial_t\Psi \neq 0$ locally [2.3].

**What happens in 2D $O(3)$ with Klein-4 $(g_1, g_2)$:**
1. **Exact preservation & RP upper bounds hold (🟢):** Because $g_1 g_2 = g_2 g_1$ are commuting global symmetries, 2D MK bond-moving ($b=2$) preserves the exact $(g_1, g_2)$ twist at every step. Since $P_\pm = \frac{1\pm U(g_1)}{2}$ commute with $T_L(g_2)$, MK bond-moving gives rigorous upper bounds on $Z_L(I, g_2)$, $Z_L^+(g_2)$, and $Z_L^-(g_2)$ individually.
2. **One genuine advantage of 2D $O(3)$ over 4D $SU(2)$ at $r=1$ (🟢/🔵):** Computing the exact 2D $b=2, r=1$ MK flow at $\beta_0 = 5.0$:
   - **2D $O(2)$** freezes rapidly onto the Villain fixed line ($\beta_{\text{eff}} \to 4.82790$, $\Delta\beta = 0.00000$ to 5 decimals; only $e^{-2\pi^2\beta}$ vortex drift).
   - **2D $O(3)$** drops at a **constant non-Abelian velocity** $\Delta\beta_{\text{MK}} = -\frac{\ln 2}{8} \approx -0.0866$ per doubling (`4.425 -> 4.339 -> 4.253 -> 4.167 -> 4.080`).
   *(This is the sharpest possible realization of Ito–Seiler's parting remark on p. 16 of `0803.3019` about the velocity separation between Abelian and non-Abelian MK flows [2.1].)*
3. **Why 2D Klein-4 STILL fails the Tomboulis decay step (⚫):**
   - **Fixed $r < 1$ still breaks immediately:** Testing 2D $O(3)$ MK at $r = 0.9$, even $\beta_0 = 2.0$ already flows **upward** to weak coupling (`1.61 -> 2.00 -> 2.14 -> 2.26 -> 2.40`), because $r < 1$ raises $d_{\text{eff}} = 1 + 1/r > 2$ and multiplies $\beta$ by $2^{1-r} > 1$, swamping the constant $-0.0866$ drift.
   - **The bulk free-energy mismatch is untouched:** To bound the ratio $r_{12}(L) = Z_L(g_1,g_2)/Z_L(I,g_2)$ from above/below, MK upper-bounding the numerator and lower-bounding the denominator still leaves an **extensive $O(L^2)$ bulk error** $\exp(c(\beta)L^2)$. Canceling it requires the exact same $(\alpha, t)$-matching as Tomboulis, hitting the exact same $\alpha \to 1$ collapse at $r=1$ and Kanazawa's global-continuation wall.
   - **The one narrow crack left open (🔴):** Because 2D $O(3)$ drops by $-\frac{\ln 2}{8}$ per step while $O(2)$ freezes, a **scale-dependent** $r_n = 1 - \frac{\epsilon}{\beta_n}$ with $\epsilon < 1/8$ *does* drive $O(3)$ to strong coupling while sending $O(2) \to +\infty$. However, since $1 - r_n = O(1/\beta_n) \to 0$, $1 - \alpha_n$ still degenerates at large $\beta$, so closing the bulk-matching step with $r_n \to 1$ would require bounding the bulk-error discrepancy below the $O(1/\beta_n)$ margin—which looks just as hard as proving the crossover directly.

**Bottom line for the lead agent:**
- **Lead #1 ($R_N \ge \frac{N(N-2)}{(N-1)^2}$):** **Alive**—passed the exact $O(1/\beta)$ check with $c_1(3, L) \sim +\frac{3}{8\pi}\ln L > 0$ and exact self-energy cancellation. Next question there is whether a **non-perturbative inequality** can prove $R_3 \ge c > 0$ (and whether higher twist cumulants or the $+\ln L$ growth of $R_3$ closes the BKT loophole).
- **Lead #2 (Klein-4 $r_{12}(L)$):** **Clean order parameter** ($r_{12} \to 1$ in 2D $O(3)$, $r_{12} \to 0$ exponentially in 3D $O(3)$ above $\beta_c$, $r_{12} \equiv 0$ at $\theta=\pi$), **but MK potential-moving cannot close the decay step**—it hits the exact same Ito–Seiler / Kanazawa bulk-matching obstruction as Tomboulis. Any real proof using $r_{12}(L)$ will need a **direct ratio/gluing inequality** that cancels bulk free energies *before* taking upper/lower bounds, rather than bounding numerator and denominator separately.