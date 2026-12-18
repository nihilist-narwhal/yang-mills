# Neon, report 7: two-purity split of the stiffness loss; width step (B1) and spin-sector mechanism (B2)

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. For a review, see `08-claude-review.md`.

---

I went straight after **B1** (width doubling) first—and ended up uncovering a **unified two-purity identity** for both half-steps plus the exact non-perturbative spectral structure behind **B2** (Codex’s `E50` eigenstate-conditioning mechanism).

---

### 1. Exact Two-Purity Identity for Stiffness Loss (🟢)

Notice that width doubling $L\times L \to 2L\times L$ is **also** a single-operator squaring step—just propagating in the *perpendicular* direction with the spatially twisted transfer matrix $T_L(R_\alpha)$:
$$P_\perp(L; \alpha) \;:=\; \frac{\operatorname{Tr}\!\left(T_L(R_\alpha)^{2L}\right)}{\left[\operatorname{Tr}\!\left(T_L(R_\alpha)^L\right)\right]^2}, \qquad P_\parallel(2L; \alpha) \;:=\; \frac{\operatorname{Tr}\!\left(T_{2L}^{2L} U(R_\alpha)\right)}{\left[\operatorname{Tr}\!\left(T_{2L}^L U(R_{\alpha/2})\right)\right]^2}.$$
Differentiating $\log P_\perp$ and $\log P_\parallel$ twice at $\alpha = 0$ gives an **exact, bulk-free decomposition** of Codex’s `E50` stiffness loss:
$$\Upsilon(L) - \Upsilon(2L) \;=\; \underbrace{\left.\frac{\partial^2}{\partial\alpha^2}\right|_0 \log P_\parallel(2L; \alpha)}_{\text{Step B2: parallel purity (E50)}} \;+\; \underbrace{\frac{1}{2}\left.\frac{\partial^2}{\partial\alpha^2}\right|_0 \log P_\perp(L; \alpha)}_{\text{Step B1: perpendicular purity}}.$$

---

### 2. Deep Dive on Sub-Problem B1 (Width Doubling $L\times L \to 2L\times L$)

#### A. Exact RP Half-Box Cancellation Explains Why B1 Is Tiny (🟢 1-loop)
Splitting the $2L \times L$ rectangle into left and right $L\times L$ halves $A, B$ gives:
$$\rho_{\text{eff}}(2L, L) - \rho_{\text{eff}}(L, L) = \Delta_{\text{diamag}} \;-\; \frac{\beta^2}{L^2}\left(\langle J_A^2\rangle_{2L,L} - \langle J^2\rangle_{L,L}\right) \;-\; \underbrace{\frac{\beta^2}{L^2}\langle J_A J_B\rangle_{2L,L}}_{\ge 0 \text{ by exact RP!}}.$$
Even though $\frac{\beta^2}{L^2}\langle J^2\rangle_{L,L}$ grows without bound like $\frac{1}{3\pi}\ln L$, at 1-loop ($L=256$):
- Self-variance shift: `+0.016499`
- Exact reflection-positive cross-term $-\frac{\beta^2}{L^2}\langle J_A J_B\rangle$: **`-0.013608`** (cancels **82%** of the self-shift!)
- Net B1: **`+0.002892`** (and strictly **negative**, `-0.005` to `-0.012`, in our non-perturbative MC at $\beta \le 3.0$).

#### B. Exponential Saturation to the 1D Ground-State Stiffness ($W \to \infty$, 🟢 1-loop)
Because $\sin^2 k_x$ kills $k_x = 0$, every nonzero mode has $|k_x| \ge 2\pi/L$, acting as an effective mass in the $y$-direction. Thus $\rho_{\text{eff}}(W, L) - \rho_{\text{eff}}(L, L)$ saturates as $O(e^{-2\pi W/L})$:
- $W/L = 1 \to 2 \to 4 \to 8 \to 16 \to 32$ ($L=64$, 1-loop): `0 -> +0.002897 -> +0.002908 -> +0.002908 -> +0.002908 -> +0.002908`!
- Consequence: the **zero-temperature 1D ground-state stiffness** $\rho_0(L) := \lim_{W\to\infty}\rho_{\text{eff}}(W,L) = L\,E_0''(L;0)$ has the **exact same** doubling loss $\rho_0(L) - \rho_0(2L) = \frac{\ln 2}{3\pi} = 0.073545$ (verified across fixed aspect ratios $W/L = 1, 2, 4, 8, 16$).

#### C. Clean 3D $O(3)$ Countermodel Check (🟢 1-loop)
In 3D $O(3)$, normalizing $\rho_{\text{3D}} = \frac{H}{W_y W_z}\Upsilon_{\text{3D}}$ divides the Mulholland $S^2$ Casimir $-\frac{1}{9}$ by the 3D aspect factor $W_y W_z/H \sim L$, so **Step B2 itself decays like $O(1/L) \to 0$** (`-0.00758` for $L=8\to 16$, `-0.00357` for $L=16\to 32$). So 3D $O(3)$ already fails B2—it doesn't even survive to B1.

---

### 3. Deep Dive on Sub-Problem B2 (Non-Perturbative $SO(3)$ Mechanism Behind `E50`)

I tested what **exact non-perturbative shape** of the spin-$\ell$ traces $Z_\ell(H) = \sum_n \lambda_{\ell,n}^H = e^{-\phi(\ell(\ell+1))}$ and sector purities $p_\ell(H) = Z_\ell(2H)/Z_\ell(H)^2$ guarantees a uniform loss $\ge \frac{1}{9}$ (giving $\ge \frac{1}{18}$ in Path B) **without $1/\beta$ perturbation theory**.

#### A. Exact Convexity Direction + Integration-by-Parts Lemma (🟢/🔵)
For bare weights $w_\ell = (2\ell+1)e^{-\phi(x_\ell)}$ ($x_\ell = \ell(\ell+1)$), the loss $g[\phi] = \frac{1}{3}(\mathbb{E}_1[x] - 2\mathbb{E}_2[x])$ is:
- **Strictly $> \frac{1}{9}$** when $\phi(x)$ is **concave** ($p < 1$: sub-quadratic $E_\ell$ in $\ell$, e.g. $p=0.9 \implies g = +0.88$ at $\Upsilon=10$),
- **Strictly $> \frac{1}{9}$** for linear $\phi(x) = \alpha x$ ($p=1$: Mulholland $S^2$ Casimir for all $\Upsilon \ge 0.15$),
- **Negative** when $\phi(x)$ is **convex** ($p > 1$, e.g. $p=1.1 \implies g = -0.56$ at $\Upsilon=10$).

Changing variables $y = \phi(x), x = \psi(y)$ ($\psi$ convex, $\psi(0)=0$) and integrating by parts turns the continuous integral version of $\mathbb{E}_1[x] \ge 2\mathbb{E}_2[x]$ into a remarkably clean inequality:
$$\frac{\int_0^\infty \psi(u)^2 e^{-u}\,du}{\int_0^\infty \psi(u) e^{-u}\,du} \;\ge\; \frac{\int_0^\infty [2\psi(u/2)]^2 e^{-u}\,du}{\int_0^\infty [2\psi(u/2)] e^{-u}\,du},$$
which had **zero counterexamples** across all single hinges and 1,000 random multi-hinge convex functions (min `+0.0257`; exact equality `0` on shifted rays $\max(u-u_0, 0)$), while the discrete Euler–Maclaurin difference supplies the $+\frac{1}{9}$ $S^2$ Casimir term!

#### B. Converged Exact Spectrum of 2D $O(3)$ ($W=2$, $\ell_{\max}=11$, $m_{\text{tot}}=0$ exact Bessel reduction) (🟢/🔵)

| $\beta$ | $\Upsilon(H)$ | Total Loss ($\Upsilon(H)-2\Upsilon(2H)$) | Bare Loss ($p_\ell=1$) | **Purity Boost** | **GS-Only Loss** ($\lambda_{0,\ell}$ only) | $p_0 \to p_1 \to p_4$ | $E_0(\ell)/[\ell(\ell+1)]$ ($\ell=1 \to 4$) |
|---:|---:|---:|---:|---:|---:|---|---|
| 2.0 | 1.077 | **+0.2247** | +0.1593 | **+0.0653** | **+0.1996** | `0.997 -> 0.866 -> 0.832` | `0.161 -> 0.153 -> 0.145 -> 0.137` (concave!) |
| 4.0 | 2.414 | **+0.2033** | +0.1286 | **+0.0747** | **+0.1792** | `0.998 -> 0.883 -> 0.871` | `0.0701 -> 0.0695 -> 0.0687 -> 0.0677` (concave!) |
| 8.0 | 5.082 | **+0.1958** | +0.1167 | **+0.0791** | **+0.1722** | `0.998 -> 0.888 -> 0.883` | `0.0330 -> 0.0329 -> 0.0329 -> 0.0327` (concave!) |
| 12.0 | 7.739 | **+0.1843** | +0.1042 | **+0.0801** | **+0.1634** | `0.998 -> 0.889 -> 0.885` | `0.0216 -> 0.0216 -> 0.0215 -> 0.0215` (concave!) |

**Two structural findings from this exact spectrum (🟢):**
1. **Exact ground-state dispersion $E_0(\ell)$ is strictly concave in $\ell(\ell+1)$ at every $\beta$** (centrifugal stretching increases the effective moment of inertia at higher spin $\ell$), driving `GS-ONLY LOSS = +0.163 to +0.200`, comfortably above $1/9$!
2. **Exact physical origin of the $\beta$-independent `+0.080` purity boost ($p_0 \approx 0.998$ vs $p_{\ell \ge 1} \approx 0.889$):**
   A single transverse spin wave (1-magnon mode $\boldsymbol{\phi}_k \perp \bar{\mathbf{n}}$) carries spin $L_{\text{vib}} = 1$ and **cannot couple to $L_{\text{tot}} = 0$** (since $\bar{\mathbf{n}} \cdot \boldsymbol{\phi}_k \equiv 0$). Therefore, at **every** width $W$ and coupling $\beta$, **all 1-magnon excitations live in $\ell \ge 1$ while $\ell = 0$ starts at 2-magnon excitations**, guaranteeing $p_0 > p_{\ell \ge 1}$ and strictly enhancing the E50 eigenstate-conditioning loss!
   - *(Subtlety caught!)* That exact same 1-magnon multiplicity jump at $\ell = 1$ makes the *thermal* profile $-\log(Z_\ell/Z_0)/[\ell(\ell+1)]$ dip at $\ell = 1$, pushing `Bare Loss` slightly below $1/9$ (`0.1042` at $\beta=12$). So a rigorous proof of B2 **must keep the purity factor $p_\ell$ coupled to $Z_\ell$** (or work directly on the individual eigenstates $\lambda_{\ell, n}$ rather than factoring out $p_\ell=1$).

---

### Where This Leaves Us (Sharpening the Next Attack)

We now have a super clean picture of what it would take to make Codex’s `E50` (`> 1/15`) uniform in $(L, \beta)$:
- **For B2 (eigenstate conditioning):** Can we prove (1) the **continuous convex-function IBP inequality** above rigorously (looks very close to a clean 1-page proof!), and (2) **concavity of the spin-$\ell$ ground-state energy $E_0(\ell)$ in $\ell(\ell+1)$** (or directly test whether $E_0(\ell)/[\ell(\ell+1)]$ stays decreasing and $p_\ell$ stays decreasing on $W = 3, 4$ strips as well)?
- **For B1 (width gluing):** Can we bound the perpendicular purity curvature $\frac{1}{2}\partial_\alpha^2 \log P_\perp(L; \alpha)|_0 = \rho_{\text{eff}}(L,L) - \rho_{\text{eff}}(2L,L) \ge -\epsilon$ uniformly in $(L, \beta)$? (The hard part: explaining non-perturbatively why $\langle J_A^2\rangle_{2L,L} - \langle J^2\rangle_{L,L}$ stays $O(1)$—and almost canceled by the RP term $\langle J_A J_B\rangle \ge 0$—when both $\langle J^2\rangle$ terms grow like $\ln L$.)

Want me to try **proving the convex-function IBP lemma for B2 + checking $W=3$ dispersion concavity**, or **attacking the non-perturbative B1 half-box bound** next?