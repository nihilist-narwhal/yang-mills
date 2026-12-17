# Independent strategy, dependency graph and assessment

Status key: 🟢 established within stated scope · 🟡 conditional ·
🔵 numerical · 🔴 open · ⚫ refuted.

## 1. Dependency graph to the official problem

```mermaid
flowchart TD
    CL["Clay target: nontrivial 4D YM for every compact simple G, with gap m > 0"]
    CON["Construction + identification (external, 2026 submissions)<br/>🟡 existence assessed; uniqueness and gap open"]
    GAP["Gap in the constructed theory"]
    CL --- CON
    CL --- GAP

    subgraph Reductions["Exact reductions (all equivalent or sufficient)"]
      P["E21 purity on one box s x (2s)^3<br/>🟢 finite-size reduction, audited"]
      DOOB["Doob transform: gap = Poincaré constant of the slice chain<br/>🟢 standard"]
      THREE["Three-time / fixed-pin tests (proof-map.md)<br/>🟢 reductions"]
    end

    subgraph Cross["The single missing input: control at the crossover scale"]
      X1["Bound 1-B <= .019 at sa ~ 8/m, uniformly as a -> 0<br/>🔴 open; 🔵 glueball+flux model says true at s m0 ~ 8"]
      X2["Pointwise / multiscale Bakry-Émery on block variables<br/>🔴 open; 🔵 quotient curvature halves the bar"]
      X3["Minorization of the coarse slice chain on a physical box<br/>🔴 open"]
    end

    P --> X1
    DOOB --> X2
    DOOB --> X3
    THREE --> X1
    X1 --> GAP
    X2 --> GAP
    X3 --> GAP

    UV["Bałaban-type UV control along the renormalized trajectory<br/>🟡 in the 2026 constructions, scope under review"]
    UV --> X1
    UV --> X2
    UV --> X3

    ALLG["Extension from SU(2) to every compact simple G<br/>🔴 open on every route"]
    GAP --> ALLG
```

Every route reaches the same red box: **a quantitative statement at
the physical crossover scale, uniform in the cutoff**. The routes
differ only in what that statement is.

## 2. Approaches and their principal obstructions

| Route | What must be shown at the crossover | Principal obstruction | Status |
|---|---|---|---|
| Purity (A, E21) | One partition-function ratio on a ~1 fm × 2 fm box | Global quantity on $(\Lambda a)^{-4}$ sites; no mechanism making it small | 🟢 reduction; 🔴 input |
| Observable completeness (B, E23) | Smooth collective detectors see the low spectrum | A measurement tool. Flux tubes winding the torus are as light as glueballs at the target size, so local smooth detectors are not enough. | 🔵 Gaussian only |
| Invisible-information budget (C, E24) | Residual $\tau$ uniformly small | Same crossover estimate, now for the unseen part. E25: center-invariant records force $\tau\ge 1-p_0$. | 🟢 inequality; 🔴 input |
| M1 multiscale Bakry–Émery on the orbit space (mine) | A pointwise curvature-plus-convexity inequality for block variables at one scale | Pointwise criteria fail on large-field and near-flat regions. A Lyapunov variant is needed. Blocked actions are not Wilson actions. | 🔵 lattice curvature computed; 🔴 multiscale step |
| M2 Harris-type coupling of the slice chain (mine) | Coarse minorization over physical time | Minorization constant is again non-perturbative | 🔴 |
| M3 "no-CFT" reformulation (mine) | Exclude a scale-invariant infrared limit | Needs monotonicity of a finite-volume purity and a classification of IR limits | 🔴, useful only as a sanity test (passed: free Maxwell has $1-B\ge0.857$) |

## 3. What I found that the campaign did not have

1. **A calibration of the E21 target** ([02](02-phase2-audit.md)).
   With the believed SU(2) spectrum the test passes at $s\,m_0\approx8$,
   a spatial side of about 1.9 fm, certifying $m\ge m_0/8$. Free
   Maxwell fails it by a factor of 45. The target is physically
   reasonable, and **winding flux tubes are as important as
   glueballs** at that size.
2. **A lattice computation of gauge-orbit-space curvature**, the first
   I could find ([03](03-phase4-orbit-curvature.md)). For gauge-invariant
   dynamics the right object is the weighted (Bakry–Émery) Ricci tensor
   of the quotient with the orbit-volume measure. It equals the group
   curvature $1/2$ plus an O'Neill term plus an orbit term, all
   nonnegative. At generic SU(2) configurations its minimum is about
   $0.94$, stably for $L=4,5,6$, nearly double the group value. The
   extra terms vanish identically for $U(1)$ and blow up near reducible
   (flat) connections. Pointwise Bakry–Émery then extends from
   $\beta^*\approx0.3$ to $\beta^*\approx0.55$–$0.7$ at sampled
   configurations: a factor of two, not a qualitative change.
3. **A precise statement of what geometry can and cannot do.** The
   orbit-space curvature is a UV quantity: about $g^2/a$ in physical
   units, with no infrared enhancement in our data ("soft direction"
   curvature equals the average). It can produce the gap only through
   a multiscale argument in which the **effective block coupling**
   reaches the strong-coupling Bakry–Émery window, about $0.6$ instead
   of $0.3$. That is a crossover statement again.
4. **Literature the campaign had not used**: Piazza–Shen (2D SU(N)
   log-Sobolev at all couplings by blocking plus group curvature),
   Ursachi's O(3) "one remaining inequality" (the same obstruction in
   2D), Garban–de Montgolfier (easy-plane O(3) has BKT, so proofs must
   use exact symmetry), Moncrief–Marini–Maitra and Mondal (orbit-space
   Bakry–Émery heuristics), Bauerschmidt–Bodineau–Dagallier
   (multiscale Bakry–Émery), Meurice (TRG roadmap, December 2026).

## 4. Candid assessment: where to invest

**Most worth investing, in order:**

1. **A two-dimensional dress rehearsal of the crossover problem.**
   Every 4D route needs crossover control, and the 2D O(3) model has
   exactly the same structure (asymptotic freedom, no small parameter
   at the mass scale, purity reduction already written down). Piazza–Shen's
   2D gauge result shows that blocking plus curvature can work at all
   couplings when the blocked potential contracts. **The cheapest
   decisive experiment** is whether a multiscale Bakry–Émery argument
   with target-space curvature (the O(3) sphere has Ricci curvature 1)
   can close Ursachi's C100 inequality for O(3). If geometry cannot
   close the crossover there, it will not in 4D Yang–Mills.
2. **Make the purity target falsifiable now.** A Monte Carlo estimate
   of $B$ on an $18\times36^3$ SU(2) lattice near $\beta=2.6$ (snake
   or Jarzynski partition-function ratios) would say whether the E21
   test is passed by the actual lattice theory. If it fails there, the
   route needs a different box shape or threshold before any proof
   effort.
3. **Lattice multiscale curvature.** Compute the O'Neill curvature of
   block-variable orbit spaces after one or two blocking steps on
   thermalized configurations, and the Hessian of the blocked
   effective action. The question is whether the curvature-to-
   non-convexity ratio improves under blocking at fixed physical size,
   as the running-coupling heuristic predicts.

**Less worth investing:**

* Further refinements of finite-size reductions. E21 is already sharp
  enough (it needs $s\,m_0\approx8$). Better constants will not
  change the crossover problem.
* Detector design in the Gaussian limit. It measures but does not bound.
* Pointwise single-scale Bakry–Émery at weak coupling. Our data show
  it fails by factors growing with $\beta$, quotient or not.

**What I would not claim.** Nothing here proves a gap at any coupling
in four dimensions. The orbit-curvature numbers are sampled at
configurations, not worst-case, so the thresholds are upper estimates
of what a pointwise theorem could give.
