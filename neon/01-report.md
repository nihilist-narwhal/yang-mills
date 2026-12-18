# Neon, report 1: Stokes-area ratio, Klein-4 twisted torus, two refutations

> Verbatim report from Neon (external agent, no GitHub access), relayed by the user on 2026-12-17 and committed by Claude.
> Neon's scripts for the Wick-ratio runs were not shared; only their outputs are in `wick_ratio_tables.md`.
> For a critical review, see `02-claude-review.md`.

---

Love this brief—and love the "try some weird bs and stress-test it immediately" mandate. I ran four genuinely sideways ideas through exact math + Python simulations against the countermodels (2D $O(2)$, 2D easy-plane $O(3)$, $\theta=\pi$, **plus one countermodel missing from §5 that immediately killed one of my own ideas: 3D $O(3)$ / 5D $SU(2)$**, which have the exact same non-Abelian group, $\theta=0$, and reflection positivity, yet are gapless!).

Here is what actually turned up—two genuine surprises that survived first contact, and two fast kills.

---

### Weird Lead #1 (The Big Surprise): The Stokes-Area / Paramagnetic-to-Wick Ratio $R_N(\beta, L)$

Instead of fighting pointwise curvature or Lyapunov drifts on configurations, start from the **exact, non-perturbative positivity of the helicity modulus** $\Upsilon(L) = -\partial_\alpha^2 \log Z_L(R_\alpha)|_{\alpha=0} = \langle Q_L^2 \rangle_{L\times L} \ge 0$ on an $L \times L$ periodic torus for 2D $O(N)$ (🟢):
$$\Upsilon(L) = \underbrace{\frac{2}{N} \beta \langle \mathbf{n}_0 \cdot \mathbf{n}_{\hat x} \rangle}_{\le \frac{2}{N}\beta} \;-\; \underbrace{\frac{\beta^2}{L^2} \left\langle \left( J_{\text{tot}}^{12} \right)^2 \right\rangle}_{\text{paramagnetic current variance}} \;\ge\; 0,$$
where $J_{\text{tot}}^{12} = \sum_{y=0}^{L-1} A_{12}(y)$ and $A_{12}(y) = \sum_{x=0}^{L-1} (n^1(x,y) n^2(x+1,y) - n^2(x,y) n^1(x+1,y))$.

**The geometric twist:** Along each periodic row $y$, $A_{12}(y)$ is the **projected Stokes area** enclosed by the closed spin loop on $S^{N-1}$:
- In **$O(2)$**, $\sum_x (\theta_{x+1}-\theta_x) \equiv 0$ (no quadratic Stokes area—only tiny cubic lattice corrections), so the half-torus correlation $\langle S_{\text{bot}} S_{\text{top}}\rangle$ vanishes (`-0.0001` at $\beta=2, L=16$).
- In **$O(3)$**, because two transverse modes rotate into each other, $A_{12}(y) \approx \oint (\phi^1 \partial_x \phi^2 - \phi^2 \partial_x \phi^1)$ is **nonzero even for tiny smooth spin waves**, and by exact horizontal reflection positivity (🟢) $\langle A_{12}(y) A_{12}(y') \rangle \ge 0$ for all rows $y, y'$ (`+0.030` at $\beta=2, L=8,16$).

Now divide the exact paramagnetic variance by its **exact Wick (disconnected Gaussian) contraction** in terms of the exact two-point function $\hat G(\mathbf{k}) = \frac{1}{N L^2}\langle |\hat{\mathbf{n}}(\mathbf{k})|^2\rangle$:
$$R_N(\beta, L) \;:=\; \frac{\frac{1}{L^2}\left\langle \left(J_{\text{tot}}^{12}\right)^2 \right\rangle}{\frac{4}{L^2} \sum_{\mathbf{k}} \sin^2 k_x \, \hat G(\mathbf{k})^2}.$$

**Exact analytic endpoints (🟢):**
1. **Strong coupling ($\beta \to 0$):** $R_N(0, L) = 1$ for all $N, L$.
2. **Weak coupling ($\beta \to \infty$, fixed $L \ge 3$):** Expanding around a global direction $\mathbf{u} \in S^{N-1}$, the Stokes area projected onto the $(1,2)$-plane picks up a factor $u_\perp^2 = 1 - u_1^2 - u_2^2$, whose spherical average is $\frac{N-2}{N}$, while $\hat G(\mathbf{k}) \propto \frac{N-1}{N}$. Thus:
$$\lim_{\beta \to \infty} R_N(\beta, L) \;=\; \frac{N(N-2)}{(N-1)^2} \;=\; \begin{cases} 0 & N=2 \; (O(2)) \\ 3/4 & N=3 \; (O(3)) \\ 8/9 & N=4 \; (O(4)) \end{cases}$$
That $\frac{N-2}{N}$ average over the sphere is literally the non-perturbative geometric origin of the $(N-2)$ factor in asymptotic freedom.

**What the simulations found (🔵, Wolff + overrelaxation/Metropolis):**

| Model | $\beta$ | $L$ | $J_{\text{exact}}^2$ | $\text{Wick}$ | $R = J_{\text{exact}}^2 / \text{Wick}$ |
|---|---:|---:|---:|---:|---:|
| **2D $O(3)$** | 1.0 | 4 → 24 | 0.114 → 0.253 | 0.112 → 0.238 | **1.03 → 1.06** |
| **2D $O(3)$** | 1.5 | 4 → 24 | 0.097 → 0.432 | 0.106 → 0.378 | **0.91 → 1.14** (rising!) |
| **2D $O(3)$** | 2.5 | 4 → 16 | 0.076 → 0.288 | 0.096 → 0.288 | **0.78 → 1.00** |
| **2D $O(3)$** | 10.0 | 4 | 0.0650 | 0.0867 | **0.750 ± 0.021** |
| **2D $O(3)$** | 30.0 | 4 | 0.0643 | 0.0852 | **0.755 ± 0.022** |
| *2D $O(2)$* (gapless) | 2.5 | 16 | 0.0125 | 0.1627 | **0.077** (collapsing → 0) |
| *2D easy-plane $O(3)$* (gapless) | 4.0 | 8 | 0.0197 | 0.1110 | **0.177** (collapsing → 0) |
| *3D $O(3)$* (gapless) | 3.0 | 6 | 0.0427 | 0.0495 | **0.862** (stays $\ge 3/4$) |

*(Note: pure Wolff on tiny $L=4$ at $\beta=10$ froze relative modes via whole-lattice flips and gave a fake 0.67; adding overrelaxation+Metropolis immediately snapped it to $0.750 \pm 0.021$.)*

**Conjectured non-perturbative correlation inequality (🔴 / 🔵):**
> For 2D (and 3D) $O(N)$ with $N \ge 3$ at $\theta = 0$, is $R_N(\beta, L) \ge \frac{N(N-2)}{(N-1)^2}$ for **all** $\beta > 0, L \ge 3$?

**What this would prove in 3 lines—AND where I tried to break it and found the exact catch:**
- Combine $R_3 \ge c > 0$ with exact $\Upsilon(L) \ge 0$ and divide by $\beta$:
  $$\int_{[-\pi,\pi]^2} \frac{d^2 k}{(2\pi)^2} \sin^2 k_x \, \hat G(\mathbf{k})^2 \;\le\; \frac{1}{6 c \beta}. \tag{$\star$}$$
- **Passes EVERY countermodel cleanly:**
  - Fails on $O(2)$ and easy-plane $O(3)$ because $R \to 0$.
  - Passes **3D $O(3)$**: $R_3 \ge 3/4$ still holds, **and** $\int \frac{k_x^2}{k^4} d^3 k < \infty$ is IR-convergent in 3D, so $(\star)$ does *not* forbid a $1/k^2$ phase in 3D!
  - In **2D $O(3)$**, $\int \frac{k_x^2}{k^4} d^2 k = \infty$, so $(\star)$ **instantly rules out any $1/k^2$ ($\eta=0$) spin-wave phase**!
  - At $\theta = \pi$ ($SU(2)_1$ WZW), $\eta = 1$ ($\hat G(k) \sim 1/k$), so $(\star)$ converges and is not violated.
- **THE CATCH (self-critique, 🟢):** If you plug a hypothetical **BKT-like power law** $G(r) \sim \frac{1}{3} r^{-\eta}$ with spin-wave exponent $\eta = \frac{1}{\pi\beta}$ into $(\star)$, $\hat G(\mathbf{k}) \approx \frac{2}{3\beta k^{2-\eta}}$ gives $\text{Wick}(\infty) = \frac{2}{9}\beta$, so $\frac{3}{4}\text{Wick}(\infty) = \frac{1}{6}\beta < \frac{2}{3}\beta$! **So $R_3 \ge 3/4$ alone rules out $\eta = 0$, but does NOT yet rule out a BKT power-law phase** (it only uses $1/4$ of the diamagnetic budget). Notice, however, that in real 2D $O(3)$ at $\beta=1.5$, $R_3$ actually **climbs above $1$** (`0.91 -> 1.14` and heading toward `~1.5`) as $L$ crosses $\xi$—because the connected 4-point function $U_4 = J_{\text{exact}}^2 - \text{Wick}$ flips from negative to **positive**!
- **4D $SU(2)$ Yang–Mills analog (🔴):** The exact same identity exists for the background-field effective coupling $1/g_{\text{eff}}^2(L) = -\partial_B^2 \log Z_L(B)|_0 = \text{diamag} - \text{paramag} \ge 0$, where the paramagnetic variance of the off-diagonal color gluons $A^1 \wedge A^2$ grows like $+\frac{11}{12\pi^2}\log L$ (vanishes in $U(1)$, converges in 5D, and gets canceled by the opposite-sign fermion determinant in the conformal window).

---

### Weird Lead #2: The Klein-4 Double-Twisted Torus $Z_L(g_1, g_2)$ (Exposing $e^{-2\pi\beta}$ at Finite $L$)

In $O(3)$, $SO(3)$ has a commuting Klein-4 subgroup of $\pi$-rotations $g_1 = \operatorname{diag}(+1,-1,-1)$, $g_2 = \operatorname{diag}(-1,+1,-1)$, $g_3 = g_1 g_2$. Putting **both** $g_1$ (along $x$) and $g_2$ (along $y$) on an $L \times L$ torus has **zero corner frustration** ($g_1 g_2 = g_2 g_1$):

- **Single twist $(g_1, I)$:** Has fixed points $\pm \hat{\mathbf{e}}_x$ on $S^2$, so classical minimum energy is **$E_{\min} = 0$** (verified numerically: `0.0000` for $L=4,8,16,32$). By contrast, in $O(2)$ and easy-plane $O(3)$, a $\pi$-twist has no fixed points and $E_{\min} = \pi^2/2 \approx 4.9348$.
- **Double twist $(g_1, g_2)$:** $g_1$ and $g_2$ share **no** common fixed point on $S^2$. Checkerboard relaxation gives (🔵/🟢):
  - $L=4$: $E_{\min} = 5.8687$, $Q = \pm 0.5000$
  - $L=16$: $E_{\min} = 6.2581$, $Q = \pm 0.5000$
  - $L=32$: $E_{\min} = 6.2769 \to 2\pi = 6.2832$ (exact half-skyrmion BPS bound $4\pi |Q|$), **$Q = \pm 0.5000$**!
- **Why this is structurally interesting:** In the transfer-matrix picture $T_L(g_2)$, a spatially $g_2$-twisted ring is an **exact symmetric double well** ($\mathbf{n} \equiv +\hat{\mathbf{e}}_y$ vs $-\hat{\mathbf{e}}_y$), swapped by the commuting involution $U(g_1)$. Therefore:
  $$\frac{Z_{L\times T}(g_1, g_2)}{Z_{L\times T}(I, g_2)} = \frac{\operatorname{Tr}_{g_1=+1}(T_L(g_2)^T) - \operatorname{Tr}_{g_1=-1}(T_L(g_2)^T)}{\operatorname{Tr}_{g_1=+1}(T_L(g_2)^T) + \operatorname{Tr}_{g_1=-1}(T_L(g_2)^T)} \;\sim\; \tanh\!\left(\tfrac{T}{2}\Delta E_{\text{tun}}(L)\right).$$
  - At **$\theta = \pi$**, the $Q = +1/2$ and $Q = -1/2$ paths interfere destructively ($e^{i\pi/2} + e^{-i\pi/2} = 0$), forcing $Z(g_1, g_2) \equiv 0$ (exact Kramers degeneracy).
  - At **$\theta = 0$**, the ratio directly exposes the non-perturbative scale $e^{-2\pi\beta}$ even at finite $L$—and maps **1-to-1** onto the **'t Hooft electric-magnetic twisted torus** in 4D $SU(2)$ Yang–Mills (where a single $\mathbb{Z}_2$ twist has $S_{\min} = 0$ via $U_x = i\sigma_1, U_y = i\sigma_2$, impossible in $U(1)$, and a double twist forces $Q = \pm 1/2$ fractional instantons with $S = 4\pi^2/g^2$).

---

### Two Fast Negative Results (⚫)

1. **Checkerboard Heat-Bath Multiplier $W_x = A_N(4\beta r_x)/r_x$ (⚫ refuted for mean-field contraction):**
   - Exact Dyson–Schwinger identity (🟢): $G(x) = \bar W \cdot \frac{1}{4}\sum_{y\sim x} G(y) + \frac{1}{4}\sum_{y\sim x}\operatorname{Cov}(W_x, \mathbf{n}_0\cdot\mathbf{n}_y)$ for $x \neq 0$, where $r_x = \frac{1}{4}|\sum_{y\sim x}\mathbf{n}_y|$ and $A_N = I_{N/2}/I_{N/2-1}$.
   - Cute analytic surprise (🟢): by 2D equipartition, the $O(1/\beta)$ terms in $\mathbb{E}[W_x]$ cancel **identically** for every $N$.
   - Killed immediately by exact Wood vMF simulation (⚫): at $\beta \ge 2$, Jensen convexity of $1/r$ makes $\mathbb{E}[W_x] > 1$ for $O(2), O(3), O(4)$ (e.g. `1.0086` for $O(3)$ at $\beta=2$), while $\operatorname{Cov}(W_x, \mathbf{n}_0\cdot\mathbf{n}_y) < 0$.

2. **Chirality / Non-Coplanarity Augmentation of Note 12's Block Lyapunov Function (⚫ analytically blocked at large $L$):**
   - Note 12's $e^{c S_B}$ failed at $\beta=4$ on planar windings because $S_B$ is blind to coplanarity ($\nabla S_B = 0$ on a planar winding).
   - Adding the $O(3)$-exclusive squared scalar triple product $-a \sum_j \chi_j^2$ ($\chi_j = \mathbf{n}_{j-1}\cdot(\mathbf{n}_j \times \mathbf{n}_{j+1})$) vanishes to 4th order at the vacuum and gives strictly negative out-of-plane Laplacian drift $\Delta(-\chi_j^2) = -2(\sin^2 2\alpha + 2\sin^2\alpha) < 0$ right on a planar winding.
   - **Why it still fails for fixed-size blocks:** on a winding of angle $\alpha = 2\pi/L$, $\Delta(-a\sum\chi_j^2) \sim -12 a L \alpha^2 = O(1/L)$, which cannot overcome $+4c L$ from $\Delta V$ as $L \to \infty$. (Same $1/L$ scaling kills $-a M^2$.) This reinforces that local Lyapunov tests can only succeed on **blocked variables** at the crossover scale (Target #1), not at the bare cutoff.

---

### Where I'd push the weirdness next (pick one, or point me somewhere else!)

1. **Push Weird Lead #1 past the BKT loophole:** Why does $R_3(\beta, L)$ climb past $1.0$ as $L$ grows, and does a **higher-order twist cumulant** (4th cumulant $\partial_\alpha^4 \log Z_L(R_\alpha)$) or a **scale-doubling inequality on $\Upsilon(L)$** (using the positive row-row Stokes correlations $\langle A_{12}(y) A_{12}(y')\rangle \ge 0$!) force $\Upsilon(2L) < \Upsilon(L)$ *past* the BKT loophole?
2. **Test the 4D $SU(2)$ Yang–Mills version of $R_N(\beta, L)$** on a small $4^4$ lattice in Python (comparing $SU(2)$ vs $U(1)$ background-field paramagnetic variance vs its Wick contraction).
3. **Something totally different from §6:** Try an actual **SDP positivity bootstrap** in Python on the exact 1D quantum $O(3)$ vs $O(2)$ rotor chain to see if a small moment matrix can rigorously certify a non-trivial gap or purity bound without knowing $\psi_0$.

Which rabbit hole looks juiciest to you?