# Neon, note 3: four walls, six pins, and the shape of a scale-monotone functional

> Verbatim from Neon (no GitHub access), relayed by the user on 2026-12-17 and committed by Claude. For a review, see `04-claude-review-synthesis.md`.

---

Stepping back across the classical literature (Bałaban, cluster expansions, Bakry–Émery), the two researchers' notes (`E20`–`E46`, `independent/00`–`12`), and our own experiments just now, the failures aren't a random pile of bugs. Almost everyone is crashing into the **same four walls**.

Here is the anatomy of the trap—followed by the exact mathematical shape of the object that would have to exist to escape it.

---

### Part 1: The Four Universal Failure Modes

#### 1. The Single-Scale / Coherent-Mode Wall
*Caught: Bakry–Émery curvature (`E29`, `E36`), local/block Lyapunov drifts (`notes 11–12`), our chirality Lyapunov test, heat-bath contraction.*

Any criterion that inspects a **fixed-size local region** $B$ at weak coupling $\beta \gg 1$ can be fed a **coherent long-wavelength configuration**—a planar winding of length $L \gg |B|$ in $O(3)$, or a uniform Abelian flux / near-$\pi$-flux in $SU(2)$. Inside $B$, that configuration is smooth, locally Abelian, has vanishing potential gradient, and has negative or zero local curvature.

This isn't a technical flaw in the choice of Lyapunov function—it's physical reality. At distances $r \ll \xi(\beta) \sim e^{c\beta}$, asymptotic freedom means the theory genuinely *is* almost a free massless field. **No single-scale local inequality at scale $a \ll \xi$ can ever tell a gapped non-Abelian theory apart from a gapless Abelian one in one shot.**

#### 2. The Unknown-Ground-State (Circularity) Trap
*Caught: Slice-marginal Poincaré (`E41`), Doob-transformed transfer chains, Witten Laplacian $H^{(1)}$, Eldan stochastic localization, Markov-length / CMI approaches.*

Exact Hamiltonian/transfer-matrix reformulations brilliantly dodge Euclidean topological freezing (instantons / phase slips), because a single time slice has only one classical well. **The price:** the inequality is written in terms of the unknown ground-state measure $|\psi_0|^2 = e^{-2W}$. Every time you try to prove volume-uniform mixing or a Poincaré constant for $|\psi_0|^2$ *without* knowing $W$, the estimate you need turns out to be logically equivalent to the mass gap you're trying to prove.

#### 3. The Crossover Desert (Infinite-Dimensional Explosion)
*Caught: Bałaban RG, `E21` purity bootstrap, Ursachi doubling, `E38` averaged redraw tests.*

We already know how to control both shores:
- **UV shore ($g_{\text{eff}} \ll 1$):** Nearly Gaussian; Bałaban RG works.
- **IR shore ($g_{\text{eff}} \gg 1$):** Nearly rank-1 transfer matrix; cluster expansions, `E21` purity, `E30`/`E35` strong-coupling curvature, and Ursachi doubling all fire and prove a gap.

Between them sits a finite-width desert $g_{\text{eff}} \in [g_{\text{UV}}, g_{\text{IR}}]$ where perturbation theory diverges, Hessians go indefinite (`E36`), and tracking the full infinite-dimensional effective action $S_{\text{eff}}(L)$ explodes. Every reduction in the repo successfully shrinks the Millennium Problem to crossing this desert uniformly as $a \to 0$—and stops at the shoreline.

#### 4. The Six-Pin Countermodel Filter (Why Shortcuts Prove False Theorems)
Any candidate mechanism has to thread **six** distinct countermodels. Each one kills a whole family of proof ideas:

| Pin | Countermodel | What family of arguments it kills |
|---|---|---|
| **1** | 2D $O(2)$, 4D $U(1)$ Maxwell | Anything linear, Gaussian, or blind to non-Abelian commutators |
| **2** | 2D easy-plane $O(3)$ | Anything using only $\pi_1 = 0$ or positive curvature without **full isotropy** |
| **3** | **3D $O(3)$ and 5D $SU(2)$** *(missing from §5!)* | Anything purely group-theoretic/algebraic/Hairy-Ball that doesn't **explicitly break above critical dimension** ($d=2$ for $O(3)$, $d=4$ for $SU(2)$) |
| **4** | 2D $O(3)$ at $\theta = \pi$ ($SU(2)_1$ WZW) | Anything that doesn't crucially use **strict positivity of the Euclidean Boltzmann weight** (constructive addition of topological sectors) |
| **5** | 4D $SU(N)$ + massless adjoint fermions (conformal window) | Anything using only "asymptotic freedom + $\mathbb{Z}_N$ center symmetry + reflection positivity"—the proof must use **strict spatial locality of the pure bosonic action** (no long-range determinant screening) |
| **6** | **BKT / anomalous-dimension loophole** *(caught our own Stokes-area bound!)* | Any single-scale integral bound that kills $\eta = 0$ ($1/k^2$) but still leaves room for a slow power law $r^{-\eta}$ with $\eta \sim O(1/\beta)$ |

---

### Part 2: The Mathematical Shape of the Construct That Fixes This

Reverse-engineer a key from those four walls and six pins. The construct that actually solves this **cannot** be a pointwise inequality on configuration space (Trap 1), **cannot** require knowing $\psi_0$ (Trap 2), and **cannot** track the entire infinite-dimensional effective action $S_{\text{eff}}(L)$ (Trap 3).

Its mathematical shape is a **low-dimensional, non-perturbative, scale-monotone contraction functional**—think of **Perelman's $\mathcal{W}$-entropy** in Ricci flow or **Zamolodchikov's $c$-theorem**, except living on **finite-box gluing** rather than smooth RG flows:

$$\text{A small tuple of exact, dimensionless box observables } \Phi(L) \text{ defined directly at EVERY scale } L \text{ and coupling } \beta$$

satisfying **two axioms and one trigger**:

1. **Exact Non-Perturbative Scale-Step Inequality (Crossing the Desert Without RG):**
   $$\Phi(2L) \;\le\; \mathcal{F}(\Phi(L)) \qquad \text{with } \mathcal{F}(x) < x \text{ strictly for ALL } x \in (x_{\text{IR}}, \infty),$$
   proved uniformly in the lattice spacing $a \to 0$ using only **exact box-gluing operations** (reflection positivity, Cauchy–Schwarz, convexity, and non-Abelian group integration across the shared seams of $2^d$ boxes of size $L$ glued into a $2L$-box).
   - *Why this kills Trap 1 & Trap 3 simultaneously:* You **never** need to see the exponentially small mass $e^{-c\beta}$ at bare scale $L=1$, and you **never** track infinitely many irrelevant couplings. Even a tiny $O(1/\beta)$ deficit per doubling accumulates across $n \sim \beta$ doublings and **forces** $\Phi(L_*)$ across the entire crossover desert into $(0, x_{\text{IR}}]$ in finitely many steps!
   - *Why this kills Pin 6 (BKT loophole):* In any scale-invariant gapless or BKT phase, a properly chosen dimensionless stiffness/information functional satisfies $\Phi(2L) = \Phi(L) = x_* > x_{\text{IR}}$. Strict inequality $\mathcal{F}(x) < x$ above $x_{\text{IR}}$ makes any fixed point or BKT line mathematically impossible.

2. **The Five-Pin Mechanism Inside the Gluing Step $L \to 2L$:**
   To survive all six countermodels, the strict deficit $\Phi(L) - \Phi(2L) > 0$ inside the $L \to 2L$ gluing inequality *must* have a very specific internal anatomy:
   - **Non-Abelian seam scrambling (Pins 1 & 2):** Gluing two $L$-boxes along a shared face requires aligning their boundary configurations. In Abelian theories, twists/fluxes add linearly in one tangent direction ($\Phi(2L) = \Phi(L)$). In isotropic non-Abelian theories, transverse fluctuations on the seam rotate the color frame (Stokes area / $[A_1, A_2]$ / 't Hooft twist flatness), generating a strictly positive deficit.
   - **Critical-dimension scaling (Pin 3):** The classical twist/flux energy across an $L$-box scales as $L^{d-2}$ ($O(N)$) or $L^{d-4}$ (gauge theory). At $d=2$ / $d=4$, classical stiffness is $L^0$ (marginal), so *any* positive transverse deficit wins and pushes $\Phi(2L) < \Phi(L)$. At $d=3$ / $d=5$, the classical $L^{+1}$ factor overwhelms the deficit and flips the direction of flow.
   - **Strict Euclidean positivity (Pin 4):** The gluing inequality must use positivity of the measure (reflection positivity / convex entropy / constructive addition of topological sectors like our $Q = \pm 1/2$ Klein-4 half-skyrmions). At $\theta = \pi$, destructive interference breaks positivity right around $x \sim O(1)$, letting $\Phi$ stall at the $SU(2)_1$ WZW fixed point instead of crossing into $(0, x_{\text{IR}}]$.
   - **Strict face-locality of the gluing kernel (Pin 5):** The $2^d$ sub-boxes may interact **only** across their shared $(d-1)$-dimensional faces. Integrating out massless fermions introduces non-local bulk-to-bulk determinant couplings between non-adjacent boxes, violating face-locality and allowing Banks–Zaks fixed points.

3. **The IR Trigger (Already Built!):**
   Once $\Phi(L_*) \le x_{\text{IR}}$, you don't need a new argument—the repo's existing finite-box triggers (`E21` purity bootstrap for 4D $SU(2)$, Ursachi's doubling inequality for 2D $O(3)$) fire immediately and certify a **volume-independent mass gap $m \ge c / L_*$**.

---

### Part 3: The Two Most Concrete Candidates for $\Phi(L)$

Everything we know right now points to **two concrete realizations** of that exact abstract shape:

1. **Thermodynamic / Twist-Ratio Shape (Closest to E21, Ursachi, and our two leads):**
   Take $\Phi(L)$ to be a 1- or 2-component vector built from **exact twisted partition-function ratios** on $L^d$ tori—e.g. stiffness $\Upsilon(L)$ paired with the non-Abelian $\pi$-twist / Klein-4 twist $Z_L(g_1, g_2)/Z_L(I, g_2)$ (in 4D $SU(2)$: background-field stiffness paired with the 't Hooft electric-magnetic twisted torus ratio).
   - *What's missing:* An exact **gluing inequality** bounding $\Phi(2L)$ in terms of $\Phi(L)$—something stronger than naive submultiplicativity (which is saturated by free fields!) that extracts a **strictly positive deficit** from non-Abelian seam rotations.

2. **Information-Theoretic / Shell-Contraction Shape (Closest to `main`'s `blocks.md`, `adaptive.md`, `sparse.md`):**
   Take $\Phi(L)$ to be the **strong data-processing / mutual-information contraction coefficient** $\eta(L) \in [0, 1]$ of a concentric shell of scale $L$ (how well measurements outside a $3L$-box can predict a gauge-invariant observable inside an $L$-box).
   - In a free/CFT/BKT gapless phase, $\eta(L) \to \eta_* \in (0, 1)$ is scale-invariant.
   - *What's missing:* Showing that composing two concentric $L$-shells into a $2L$-shell loses **strictly more** information than a Gaussian/Abelian channel—specifically because the middle shell's random non-Abelian color frame scrambles the relative orientation between inner and outer boundaries (literally `sparse.md`'s post-hoc color-frame erasure made scale-recursive!).

---

If you want to push on this concretely right now, the single sharpest next test is: **can we construct an explicit candidate gluing inequality $\Phi(2L) \le \mathcal{F}(\Phi(L))$ on 2D $O(3)$ (either for twist ratios or for shell mutual information) and check in Python whether $\mathcal{F}(x) < x$ actually holds *across the entire crossover* while failing on $O(2)$, easy-plane $O(3)$, and 3D $O(3)$?** Want to try building one?