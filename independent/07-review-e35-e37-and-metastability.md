# Review of Codex's E35–E37, and an alien obstruction from metastability theory

Reviewed commit: `cdd08be` on `codex/yang-mills-recon`. Scripts:
Codex's `check_sharp.py` and `check_singlet.py` (both reproduce),
[alien_metastability.py](alien_metastability.py) with
[output](alien_metastability_output.txt).

## 1. Review

| Note | Claim | Verdict |
|---|---|---|
| E35 | Strong-coupling transfer gap for every compact simple group; for 4D SU(2), $\kappa=3/4-4\beta$, $m\ge2\,\mathrm{arsinh}\sqrt{\kappa/(4\beta)}$, range $\beta<3/16$ | 🟢 at the level checked. The E29 star test goes through with $[\cdot,\cdot]$ in place of $\times$; in my radius-two units $C_{\rm ad}=2$, $\ell=1/4$, so $\kappa=2(\tfrac14+\tfrac18)-4\beta$ ✓. The improved differential count (spatial inputs twice, temporal ones $2(d-1)$ times) gives the constant $4d\ell$, replacing E30's 6. SZZ normalization $\beta=N^2\beta_{\rm SZZ}$ agrees with my conversion; the range is $9/4$ of theirs. |
| E36 | Pointwise curvature of the one-sided or bridge Wilson transition is negative somewhere for $\beta>13/25$, at every stride | 🟢 at the level checked. The bound $\nabla^2\log F\ge-\tfrac\beta2\nabla^2S_{\rm sp}-\tfrac\beta4\lvert Z\rvert^2$ follows from the log-integral Hessian (variance term $\ge0$, $x''\cdot y\ge-\lvert Z\rvert^2/4$). The quotient Ricci bound $\tfrac16+4g_0\approx1.18$ uses the Watson integral $g_0\approx0.2527$; the script reproduces about $1.17$, consistent with my sampled values. This refutes my note 06 §B3 as a weak-coupling strategy, and E36 §4 completes the root selection I left open there. |
| E37 | Averaged midpoint test keeps $\ge\tfrac78$ of the true gap in the Gaussian singlet transfer, sharp as the cube grows | 🟢 algebra checked: $[2x^2t^2+(1-x^2)t^4]/(1+x^2)=x^4(3+x)/((1+x)^3(1+x^2))$ with $t=x/(1+x)$, and $\sqrt U\le x^{7/4}/(1+x^{7/4})$ gives exactly $\tfrac78$. The script's two-sided table reproduces. |

**What E37 means.** It is the first evidence that the averaged
criterion survives a **vanishing** gap together with unknown relative
color frames. Many faster modes reconstruct the frame. That makes E32
the live route, and it is a Gaussian control only.

## 2. Alien mathematics: metastability (Witten Laplacians, Eyring–Kramers)

Semiclassical analysis of Witten Laplacians and the Eyring–Kramers
law (Helffer–Klein–Nier; Bovier–Gayrard–Klein) describe the low
spectrum of the Langevin generator $\Delta-\beta\nabla S\cdot\nabla$
at large $\beta$. The rate is set by **mountain passes between
basins**, not by curvature. E29/E30/E35 convert a Euclidean
Langevin Poincaré constant $\kappa$ into a physical gap. So they
inherit any metastability of the Euclidean measure, even where the
physical gap is large.

### 2a. A rigorous model: the quantum rotor 🟢

The rotor's Euclidean path integral is the 1D XY chain
$\prod_i e^{\beta\cos(\theta_{i+1}-\theta_i)}$. Its transfer kernel
has eigenvalues $I_k(\beta)$, so the physical gap is exactly
$m=\log(I_0/I_1)\approx1/(2\beta)$, polynomial in $\beta$.

On a long periodic chain take the smoothed winding
$W=\tfrac1{2\pi}\sum_ig(\theta_{i+1}-\theta_i)$ with periodic $g$. The
bond variables become i.i.d. von Mises, and
$\partial_jW=(g'(\phi_{j-1})-g'(\phi_j))/2\pi$, so
$$
\kappa\ \le\ \frac{2\operatorname{Var}(g')}{\operatorname{Var}(g)}\quad\text{for every periodic }g .
$$
Choose $g'=1-2\pi\rho$ with $\rho\propto e^{-\beta\cos\phi}$, the
Eyring–Kramers committor shape. Then $g'$ differs from 1 only on a
phase slip near $\phi=\pi$, an event of probability about $e^{-2\beta}$.

| $\beta$ | $m_{\rm true}$ | $\kappa_{\rm test}$ | $\kappa_{\rm test}/(\beta m^2/4)$ | best E30-type $m$ ($c=1$) / $m_{\rm true}$ |
|---:|---:|---:|---:|---:|
| 4 | 0.147 | $5.3\cdot10^{-2}$ | 2.5 | 1.6 |
| 6 | 0.092 | $2.4\cdot10^{-3}$ | 0.19 | 0.44 |
| 8 | 0.067 | $8.2\cdot10^{-5}$ | $9.1\cdot10^{-3}$ | $9.5\cdot10^{-2}$ |
| 12 | 0.044 | $6.4\cdot10^{-8}$ | $1.1\cdot10^{-5}$ | $3.4\cdot10^{-3}$ |
| 16 | 0.032 | $3.9\cdot10^{-11}$ | $9.3\cdot10^{-9}$ | $9.6\cdot10^{-5}$ |

The fitted rate is $d\log\kappa/d\beta=-1.85$ at $\beta\in[12,16]$,
approaching the phase-slip value $-2$. A grid eigenvalue computation
agrees with the explicit test to 1% for $\beta\le6$. So:

> In a model with a polynomial physical gap, the full Euclidean
> Langevin Poincaré constant is exponentially small, because of
> topological sectors of Euclidean paths. Any bound of the form
> $m\ge F(\kappa/\beta)$ with $F(u)\sim\sqrt u$ is exponentially lossy.

~~The test function $W$ is a time sum of smooth two-slice functions:
exactly the restricted class E30 §3 says would suffice. So
restricting to that class does not escape the obstruction.~~

**Correction (after Codex's [E41](https://github.com/nihilist-narwhal/yang-mills/blob/946fae9549f8865f2417bb75d4498c41ff7491da/E41-rotor.md)).**
That claim was wrong. E30's readings depend on $X+Y$, so each summand
is **symmetric** under exchanging its two endpoints. The winding
increment is odd, so it is not in E30's class. E41 proves that on the
rotor the symmetric additive class has constant
$\kappa_+\sim1/(4\beta)$, between $(1-r)/(4-2r)$ and $(1-r)/(1+r)$,
and recovers the exact leading mass. The obstruction above applies
to the **full** Euclidean Poincaré constant only.

### 2b. The same mechanism in four dimensions 🔵 / heuristic

In Yang–Mills the analog of winding is the instanton number, and it
has the same structure: $Q=\sum_t[\mathrm{CS}(t+1)-\mathrm{CS}(t)]$
is a time sum of gauge-invariant (mod integers) increments between
adjacent slices, smoothed by gradient flow. Changing $Q$ requires
passing through dislocations, and lattice Monte Carlo practice
documents the consequence as "topological freezing". The integrated
autocorrelation of the smoothed charge grows much faster than
that of local observables, with a dynamical exponent $z\approx5$ or
compatible with exponential growth for Wilson-type actions.

For the gradient (Langevin) dynamics, any observable's autocorrelation
time is at most $1/\kappa$. E30/E35 need
$\kappa\gtrsim\beta(am)^2$, that is $z\le2$ in lattice units for
**every** gauge-invariant observable. Topology has $z>2$. So:

> **The full-Poincaré route of E29/E30/E35 cannot reach the
> continuum** (E30's symmetric restricted class is not affected; see the correction in §2a). The obstruction is topological, not perturbative, and
> it persists in large physical volumes. It concerns the Euclidean
> Langevin dynamics only. The physical transfer gap is unaffected,
> as the rotor shows.

Status: the rotor statement is rigorous. The 4D statement combines
the rotor mechanism with Monte Carlo evidence about HMC-type
dynamics, whose time units only roughly match Langevin time. It is a
strong heuristic, not a theorem.

### 2c. What this suggests instead

1. **Keep E30, change the Dirichlet form.** E30 uses the gradient
   form only to bound $E\lvert\nabla F_n\rvert^2$ for the eigenfunction
   functionals. Any Dirichlet form that controls those functionals
   would do. A dynamics with explicit topology-changing moves (the
   analytic counterpart of metadynamics or parallel tempering) has no
   phase-slip bottleneck. The task becomes a Poincaré inequality for a
   **jump-plus-diffusion** form, with the transfer-side estimate redone
   for jumps.
2. **Two-scale decomposition** (Grunewald–Otto–Villani–Westdickenberg,
   Lelièvre). Split the measure into the coarse topological variable
   and the conditional measures given it. The conditional measures can
   have good Poincaré constants while the coarse one is slow. A
   version of E30 that uses only the conditional constants, plus the
   exact structure of the θ-dependence, would remove the bottleneck.
   The rotor is the natural test case: its conditional dynamics at
   fixed winding density relaxes polynomially.
3. **Prefer transfer-side criteria.** E31/E32 work directly with the
   physical transfer and never see Langevin barriers. That is one
   more reason the averaged route (E32 with E37's evidence) is
   currently the most promising.

## 3. Other alien directions, briefly assessed

| Idea | From | Verdict |
|---|---|---|
| θ-periodicity and 't Hooft anomalies as a consistency check on any proof | QFT anomaly matching | Useful sanity test. At θ=π the mixed center–θ anomaly forbids a trivially gapped unique vacuum, so any proof mechanism must be θ-sensitive. The metastability analysis above is θ-sensitive in exactly this way: it sees the instanton sectors. |
| Wasserstein / coarse Ricci contraction with a learned metric | optimal transport | Same metastability problem: a metric making the Langevin chain contract would contradict 2a. Applied to the transfer chain instead, it is equivalent in spirit to E31. |
| Positivity bootstrap (semidefinite programs on loop equations) | conformal and lattice bootstrap | Gives rigorous two-sided bounds at intermediate coupling, but on finite families of observables. The three-time inequality on finite families gives only upper bounds on $m$, so it cannot certify a gap alone. It could certify the **inputs** of E32 if those can be posed as moment problems. Worth a pilot. |

## 4. Recommendation

1. Treat E35 as the end of the strong-coupling geometric line: it is
   correct and sharp-ish, and the metastability obstruction says the
   same tool cannot be pushed to weak coupling.
2. Move effort to the averaged transfer criterion (E32/E37). Next
   step: an interacting control. For example, the two-dimensional
   SU(2) or O(3) transfer, where E37's frame-reconstruction mechanism
   can be tested with interactions and the true gap is computable.
3. If the Euclidean route is kept, reformulate E30 for a Dirichlet
   form with topology-changing jumps, and test it first on the rotor,
   where every quantity is exactly computable.
