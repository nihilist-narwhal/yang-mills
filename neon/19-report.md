# Neon, report 19

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-18 and committed by Claude. Scripts were not shared. For a review, see ` 4D SU(2) portability run (Schrödinger-functional cross-variance):20-claude-review.md`.

---

I just ran a **4D $SU(2)$ Yang–Mills Portability Run**—actually computing the exact 1-loop 4D lattice Schrödinger Functional (plus 4D $U(1)$, 4D charged scalar, and 5D $SU(2)$ countermodels) in Python—and it turned up **one huge positive surprise** and **two sharp course-corrections** for the campaign.

---

### 1. Finding the Right 4D $SU(2)$ Observable: Why Periodic $T^4$ Fails, and Why **SF Cross-Variance** Works (🟢)

- **Periodic $T^4$ has no continuous $\Upsilon(L)$:** Gauss’s law forces global color charge $\mathbf{Q} \equiv 0$ on periodic $T^3$, and inserting a non-center plaquette twist $e^{i\alpha\sigma_3}$ breaks local $SU(2)$ gauge invariance. Only discrete $\mathbb{Z}_2$ ’t Hooft twists survive on periodic $T^4$.
- **The exact gauge-invariant 4D $SU(2)$ analog is the Schrödinger Functional (SF) cross-variance:**
  Fix Abelian Dirichlet spatial links $C(\eta) = (e^{i\frac{\eta}{L}\sigma_3/2}, I, I)$ at $t = 0$ and $C(\eta')$ at $t = T$ on $T^3 \times [0, T]$:
  $$Z_{\text{SF}}(L, T;\, \eta, \eta') \;=\; \langle \psi(\eta') \mid T_L^T \mid \psi(\eta) \rangle \;=\; \sum_n \lambda_n^T \, c_n(\eta')\, c_n(\eta),$$
  and take the **mixed boundary-to-boundary derivative** at $\eta = \eta' = \eta_0$:
  $$\Upsilon_{\text{SF}}^{\text{cross}}(L, T) \;:=\; \frac{T}{L}\left.\frac{\partial^2}{\partial\eta\,\partial\eta'}\right|_{\eta=\eta'=\eta_0} \log Z_{\text{SF}}(L, T;\, \eta, \eta') \;=\; \frac{T}{L}\,\operatorname{Var}_{w(T)}(v_n) \;\ge\; 0,$$
  where $w_n(T) \propto \lambda_n^T c_n(\eta_0)^2$ is a **strictly positive probability measure on gauge-invariant eigenstates** of $T_L$, and $v_n := \partial_\eta \log c_n(\eta)|_{\eta_0}$ is a real eigenstate score!

**Why the cross-derivative $\partial_\eta \partial_{\eta'}$ beats standard SF (`Ups_anti`) cleanly (🟢):**
- Standard SF (`Ups_anti`, setting $\phi = \eta_0 - \delta, \phi' = \eta_0 + \delta$) has huge local boundary UV divergences when you change aspect ratio (`S-step = +0.471`, `T-step = -0.541` at $L=12\to 24$).
- Because $\partial_\eta \partial_{\eta'}$ differentiates two boundaries separated by distance $T$, **all local boundary UV counterterms cancel identically**—and in a gapped phase, $\operatorname{Var}_{w(T)}(v_n) \sim e^{-mT} \to 0$ exponentially!

---

### 2. Exact 1-Loop 4D $SU(2)$ Lattice Computation & Countermodels (🟢)

Building the exact lattice background-field Feynman-gauge charged-gluon block $M_{01}$ (including the spin-1 paramagnetic coupling $\pm 2i E$ from $2\operatorname{Tr}(F_{\text{bg}}[W_0, W_1])$) on $L^3 \times T$:

- **Beta-function sanity check (exact 4D $SU(2)$ $= -\frac{11\ln 2}{12\pi^2} = -0.064392$):**
  `L=4->8: -0.0941` $\to$ `L=8->16: -0.0749` $\to$ `L=16->32: -0.0689` (converging cleanly as $-0.06439 - O(1/L)$).
- **Countermodel checks:**
  - **4D $U(1)$ Maxwell:** `Total = 0`, `S-step = 0`, `T-step = 0` identically.
  - **4D Charged Scalar** (no spin-1 paramagnetism): `Total = +0.00380` (**wrong sign—positive!**).
  - **5D $SU(2)$ Yang–Mills** ($\frac{T}{L^2}\operatorname{Var}(v_n)$): `Total = -0.0203 (L=4->8) -> -0.0139 (L=6->12)` (**vanishes as $O(1/L)$**, just like 3D $O(3)$!).

**The Big Portability Result — Exact Half-Step Decomposition in 4D $SU(2)$ ($L = 8 \to 16$, $\eta_0 = 0.7$):**

| Half-step (4D $SU(2)$, $\eta_0 = 0.7$) | **Total** | **`p = 0` (zero mode)** | **`p != 0` (3D gluon sea)** |
|---|---:|---:|---:|
| **Path A, T-step** ($L^3\times L \to L^3\times 2L$) | `-0.3159` | `-0.5939` | `+0.2780` |
| **Path A, S-step** ($L^3\times 2L \to (2L)^3\times 2L$) | **`+0.2410`** | `+0.5793` | `-0.3384` |
| **Path B, S-step** ($L^3\times L \to (2L)^3\times L$) | **`-0.0207`** | `+0.0924` | **`-0.1131`** |
| **Path B, T-step** ($(2L)^3\times L \to (2L)^3\times 2L$) | **`-0.0542`** | **`-0.1069`** | `+0.0528` |
| **TOTAL** ($L^3\times L \to (2L)^3\times 2L$) | **`-0.0749`** | `-0.0146` ($\to 0$) | `-0.0603` |

**Sensitivity to $\eta_0$ in Path B ($L = 8 \to 16$):**
- $\eta_0 = 0.50$: `S-step = -0.0212`, `T-step = -0.0645` (**both negative!**)
- $\eta_0 = 0.70$: `S-step = -0.0207`, `T-step = -0.0542` (**both negative!**)
- $\eta_0 = 1.00$: `S-step = -0.0301`, `T-step = -0.0395` (**both negative!**)
- $\eta_0 = \pi/2$ (center-symmetric!): `S-step = -0.0564`, `T-step = -0.0121` (**both negative!**)

*(Note: I also checked the single $S^3$ ($SU(2)$) quantum rotor heat kernel analytically via exact Poisson summation: it gives an exact all-orders Casimir loss $-\frac{1}{3}\frac{T}{L}$—$3\times$ bigger than $S^2$'s $-\frac{1}{9}$—and in 4D $SU(2)$ Path B, the $\mathbf{p}=0$ charged-gluon mode supplies `-0.104` to `-0.128` at $L=32$, directly playing the role of E52's $S^2$ rotor!)*

---

### 3. Honest Portability Scorecard — What Survives vs What Dies in 4D $SU(2)$

| 2D $O(3)$ Tool | Ports to 4D $SU(2)$? | Exact Verdict |
|---|---|---|
| **Macroscopic stiffness $\Upsilon(L)$** | **YES 🟢** | $\Upsilon_{\text{SF}}^{\text{cross}}(L, T) = \frac{T}{L}\operatorname{Var}_{w(T)}(v_n)$ is gauge-invariant, bulk-free, UV-finite, and passes every 4D/5D countermodel. |
| **Path B split (`S-step` + `T-step`)** | **YES — EVEN CLEANER 🟢** | In 4D $SU(2)$, **both** Path B half-steps are **strictly negative** across $\eta_0 \in [0.5, \pi/2]$! **Important reversal vs 2D $O(3)$:** Path A (tall cylinders, `E60`) has a huge `+0.241` positive S-step in 4D $SU(2)$—so **Path B (wide spatial slabs)** is the portable geometry! |
| **Stop-Loss (`E59` / `E60` $I_{\text{SL}}$)** | **YES 🟢** | $\Upsilon_{\text{SF}}^{\text{cross}}$ is an exact variance $\operatorname{Var}_{w(T)}(v_n)$, so rescaled-score Gaussian smoothing + Stop-Loss ports directly to `S-step`! |
| **Discrete rotor theorem (`E52`)** | **NEEDS REFORMULATION 🟡** | Periodic trace squaring $T^L \to T^{2L}$ becomes **Boltzmann reweighting** $w_n(T) \propto \lambda_n^T c_n(\eta_0)^2 \mapsto \lambda_n^{2T} c_n(\eta_0)^2$ on gauge-invariant eigenstates. Also, unlike 2D $O(3)$ (where spatial modes helped B2), in 4D $SU(2)$ the `p != 0` gluon sea contributes **`+0.053`** to `T-step`, partially opposing `p = 0`'s `-0.107`. |
| **2D $O(3)$ scalar resistor network ($J_e = \beta r_a r_b$)** | **NO ⚫** | Strictly 2D-$O(3)$-specific. In 4D, a scalar field has the **opposite** beta-function sign (`+0.0038`); asymptotic freedom requires spin-1 paramagnetism ($\pm 2i E$), which a scalar resistor network cannot see. |

---

### 4. Bottom-Line Strategic Recommendation

This portability run changes the map in a really healthy way:
1. **The overall `E50 + E59 + E60` variance-doubling architecture *DOES* port to 4D $SU(2)$ Yang–Mills**—via the **SF cross-variance $\Upsilon_{\text{SF}}^{\text{cross}}(L, T) = \frac{T}{L}\operatorname{Var}_{w(T)}(v_n)$** on **Path B** (where *both* half-steps are strictly negative!). That means the core strategy isn't a 2D $O(3)$ dead end!
2. **Don't over-invest in the 2D $O(3)$ scalar resistor network** if Yang–Mills is the target (it neither ports to 4D spin-1 gluons nor avoids the `0.27` XY-softening gap in 2D $O(3)$).
3. **Two portable next moves** worth sharing with Claude & Codex:
   - **On 4D $SU(2)$:** Check whether an **E52-style Boltzmann-reweighting comparison theorem** holds for $w_n(T) \propto \lambda_n^T c_n(\eta_0)^2 \mapsto \lambda_n^{2T} c_n(\eta_0)^2$ (and run a small non-perturbative 4D $SU(2)$ SF lattice MC on $4^3\times 4$ vs $4^3\times 8$ vs $8^3\times 4$?—actually $4^3\times 4$ is tiny and fast enough in Python to check if Path B `S-step < 0` and `T-step < 0` survive non-perturbatively at $\beta = 2.0, 2.3, 2.6$!).
   - **On 2D $O(3)$:** Keep pushing the **portable** parts (Stop-Loss `E60` + `E55` weighted spectral comparison on Path B, not just Path A) while skipping scalar-resistor-only detours.

Want me to share this Portability Run with the team as-is, or also run a quick non-perturbative 4D $SU(2)$ lattice check of $\Upsilon_{\text{SF}}^{\text{cross}}$ on $4^3\times 4$ / $4^3\times 2$ to verify the Path B signs beyond 1-loop?