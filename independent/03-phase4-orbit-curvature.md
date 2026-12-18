# Phase 4: the curvature of the SU(2) lattice orbit space

Script: [orbit_curvature.py](orbit_curvature.py). Recorded output:
[orbit_curvature_output.txt](orbit_curvature_output.txt). Run
`python3 -B independent/orbit_curvature.py 2 3 4 5 6` (about 30 minutes;
sizes 2–4 take about 30 seconds).

## Question

Mechanism M1 of [the Phase 1 note](01-phase1-diagnosis.md) bets that
the gap comes from the curvature of the gauge-orbit space, which is
absent for Abelian groups. Singer (1981), Moncrief–Marini–Maitra
(2019) and Mondal (2023) argued this heuristically in the continuum,
where the Ricci tensor is not trace class and must be regularized.
On a lattice everything is finite-dimensional, so the claim can be
**measured**. As far as I found, this is the first such computation.

Three questions:

1. How large is the curvature that the gauge quotient adds, and does
   it survive as the lattice grows?
2. Does it single out long-wavelength directions (an infrared
   effect), or is it uniform (an ultraviolet effect)?
3. How far does it extend the pointwise Bakry–Émery criterion
   (Shen–Zhu–Zhu's strong-coupling mechanism) for the 3D Wilson
   measure $e^{-\beta S}$?

## Set-up

* Periodic spatial lattice $L^3$, SU(2) links, $E=3L^3$.
* Metric: bi-invariant, with $T_a=-i\sigma_a/2$ orthonormal. This is
  the Kogut–Susskind kinetic metric. Each link is a 3-sphere of radius
  2, with Ricci curvature $1/2$.
* Gauge group $SU(2)^V$ acting by $U_e\mapsto g_sU_eg_t^{-1}$.
* **The right curvature for gauge-invariant dynamics.** Gauge-invariant
  functions see the quotient with the *pushforward* measure, whose
  density is the orbit volume. Its Bakry–Émery Ricci tensor follows
  exactly from Bochner's formula on both sides, since the generators
  agree on basic functions (compare Lott, Comment. Math. Helv. 2003).
  For horizontal $Z$:
  $$
  \mathrm{Ric}_\infty(Z,Z)=\mathrm{Ric}_M(Z,Z)
  +2\sum_X|A_XZ|^2+\sum_{V,W}\langle T_VW,Z\rangle^2 ,
  $$
  sums over orthonormal horizontal $X$ and vertical $V,W$. So
  $\mathrm{Ric}_\infty\ge\mathrm{Ric}_M=1/2$ always: **the quotient never
  hurts, and both extra terms vanish for $U(1)$**.
* Lattice formulas. $\langle A_XY,K_{v,a}\rangle=-\tfrac12\sum_e c_e\cdot(X_e\times Y_e)$
  with $c_e=\mathrm{Ad}(U_e^{-1})\xi_a$ on links leaving $v$ and
  $c_e=\xi_a$ on links entering $v$, and $|A_XY|^2=b^TG^+b$ with $G$ the
  covariant lattice Laplacian. The orbit term uses
  $Q_{ab}(Z)=\langle\nabla_{K_a}K_b,Z\rangle=-\tfrac12\sum_eZ_e\cdot(k^a_e\times c^b_e)$
  and $\sum\langle T_VW,Z\rangle^2=\operatorname{tr}(G^+QG^+Q)$. The vertical
  part involves the *unsigned* sum $\sum_\mu[X_\mu,Y_\mu]$, as in the
  continuum identity $D_{A+tX}^*Y=D_A^*Y-t\sum_\mu[X_\mu,Y_\mu]$.
* For comparison the script also reports Singer's object, the
  Riemannian Ricci curvature $\mathrm{Ric}_B$ of the quotient with its
  own volume, from O'Neill's formula
  $R_B(X,Y,Y,X)=\tfrac14\sum_e|X_e\times Y_e|^2+3|A_XY|^2$.
* Sanity checks in the script: total-space Ricci $=1/2$; the O'Neill
  term vanishes on Abelian data; the A-tensor and the orbit term match
  finite-difference covariant derivatives; $Q(Z)$ is symmetric for
  horizontal $Z$, as it must be.

**Bakry–Émery test.** For $\mu_\beta\propto e^{-\beta S}$,
$S=\sum_p(1-\tfrac12\operatorname{Re}\operatorname{tr}U_p)$, the
criterion is $\mathrm{Ric}+\beta\,\mathrm{Hess}\,S\ge\kappa>0$. On the
full space $\mathrm{Ric}=1/2$; on gauge-invariant functions one may use
$\mathrm{Ric}_\infty$ on horizontal vectors. The Hessian of a
gauge-invariant function is the same on horizontal vectors in both.
$\beta^*$ is the largest $\beta$ for which the criterion holds **at the
sampled configuration**. A pointwise theorem needs the infimum over all
configurations, so these values are upper estimates.

## Results 🔵

**Generic configurations** (Haar, i.e. $\beta=0$). "O'Neill" is the
mean eigenvalue of $3\sum_Y|A_XY|^2$; its contribution to
$\mathrm{Ric}_\infty$ is two thirds of that.

| $L$ | horizontal dim | O'Neill mean | orbit term mean | $\min\mathrm{Ric}_B$ | $\min\mathrm{Ric}_\infty$ | soft-direction $\mathrm{Ric}_\infty$ | $\beta^*$ full space | $\beta^*$ quotient |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 48 | 0.63 | 0.043 | 0.656 | 0.798 | 0.93 | 0.310 | 0.586 |
| 3 | 162 | 0.63 | 0.042 | 0.866 | 0.916 | 0.96 | 0.337 | 0.688 |
| 4 | 384 | 0.62 | 0.042 | 0.918 | 0.939 | 0.96 | 0.296 | 0.582 |
| 5 | 750 | 0.63 | 0.042 | 0.921 | 0.942 | 0.97 | 0.287 | 0.572 |
| 6 | 1296 | 0.62 | 0.042 | 0.921 | 0.941 | 0.97 | 0.280 | 0.547 |

Metropolis-thermalized at $\beta=1$ the curvature is the same to two
digits and $\beta^*$ moves from $0.348\to0.707$ ($L=4$),
$0.339\to0.688$ ($L=5$), $0.326\to0.642$ ($L=6$).

**Weak coupling** (Metropolis-thermalized at the same $\beta$):

| $L$ | config $\beta$ | $\beta^*$ full | $\beta^*$ quotient | passes at its own $\beta$? |
|---:|---:|---:|---:|---|
| 4 | 3 | 0.55 | 1.20 | no |
| 4 | 8 | 1.23 | 3.90 | no |
| 5 | 3 | 0.57 | 1.27 | no |
| 5 | 8 | 0.93 | 3.51 | no |
| 6 | 3 | 0.53 | 1.21 | no |
| 6 | 8 | 0.91 | 3.31 | no |

**Near the reducible configuration** $U\equiv1$ (links
$e^{\epsilon\eta}$, $\eta$ Gaussian) the O'Neill term blows up. At
$\epsilon=0.05$ its mean excess over the generic value is
$c/(\epsilon^2V)$ with $c=1.50,1.25,1.43,1.55,1.59$ for $L=2,\dots,6$:
a cone singularity along the three global color directions, diluted
by volume. The full-space $\beta^*$ there is large because the Wilson
Hessian is convex near the identity.

The group part of the curvature restricted to horizontal vectors
averages exactly $\tfrac12\cdot\dim H/\dim=1/3$, as it must; the
weighted tensor restores the full $1/2$ and adds the O'Neill and
orbit terms on top.

## Interpretation

1. **The non-Abelian quotient almost doubles the usable curvature.**
   The minimum of $\mathrm{Ric}_\infty$ over horizontal directions
   converges to about $0.94$–$0.95$, against $1/2$ for the group alone,
   stably from $L=4$ on. Almost all of the gain is the O'Neill term
   $2\sum|A|^2\approx0.42$. The orbit second-fundamental-form term is
   small (about $0.04$). Both are identically absent for $U(1)$. This is
   the cleanest **pointwise** structural difference between Yang–Mills
   and Maxwell that I know, now quantified.
2. **It is an ultraviolet effect.** The curvature in the softest
   direction of the magnetic Hessian equals the average. There is no
   infrared enhancement. In physical units it is of order $g^2/a$, a
   cutoff-scale quantity, so it cannot by itself produce a gap at
   $\Lambda$. Single-scale versions of Singer's proposal (and Mondal's
   conditional theorem) must hide the crossover in their
   regularization or in the assumption that the Bakry–Émery tensor is
   positive.
3. **It doubles the strong-coupling Bakry–Émery window.** At sampled
   Haar and $\beta=1$ configurations, $\beta^*$ moves from about $0.3$
   to about $0.6$–$0.7$, independently of $L$. A quotient version of
   Shen–Zhu–Zhu, using $\mathrm{Ric}_\infty\ge1/2+2\sum|A|^2$ with an
   analytic lower bound on the O'Neill term, should therefore give an
   explicitly larger strong-coupling region. That is a modest,
   concrete theorem to aim for. 🔴 (not proved)
4. **At weak coupling the pointwise test fails by a growing factor**,
   quotient or not. The non-convexity of the Wilson action grows like
   $\beta$ while the curvature stays of order one.
5. **What this means for M1.** The geometric route is coherent only in
   its multiscale form. At each block scale, curvature of order one (in
   block units) competes with non-convexity of order $\beta_{\rm eff}$.
   The gap would follow once a block scale is reached where
   $\beta_{\rm eff}\lesssim0.6$ in the pointwise sense. The quotient
   lowers this bar by a factor of two. It does **not** remove the need
   to carry control from weak coupling to that scale. That is the
   crossover problem again, now phrased as a local, block-level
   inequality rather than a global trace ratio.

## Falsification status of M1

| Prediction made in Phase 1 | Outcome |
|---|---|
| Quotient curvature positive and absent for Abelian groups | Confirmed 🟢 (formula) 🔵 (magnitude) |
| If negligible next to the group curvature, M1 is weakened | Not negligible: it nearly doubles the curvature |
| Curvature might single out infrared directions | **Refuted** for the single-scale version ⚫ |
| Pointwise Bakry–Émery fails near flat and large-field regions | Fails on thermal weak-coupling configurations. Near-flat configurations are the *easy* case: convex Hessian and a cone-like curvature blow-up at reducible connections |

The last row corrects my Phase 1 guess. The hard configurations are
generic thermalized ones with many non-convex plaquettes, not the flat
or toron region.

## Correction log

An earlier draft of this note (never pushed) used Singer's
Riemannian $\mathrm{Ric}_B$ for the Bakry–Émery test.
That is the wrong object for gauge-invariant dynamics: the measure on
the quotient carries the orbit volume. With the correct weighted
tensor $\mathrm{Ric}_\infty$ the minimum curvature is slightly
*larger* and the thresholds are essentially unchanged, so no
conclusion changed. Both are reported in the output.
