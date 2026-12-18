# E44. A uniform flux defeats the proposed block drift

[Claude's note 10, commit fa0cdf8](https://github.com/nihilist-narwhal/yang-mills/blob/fa0cdf8f00396f9e441ca331f3df33f12912d1da/independent/10-hamiltonian-limit-theorem-and-lyapunov.md) · [E36](E36-vacuum.md) · [E45 replacement](E45-block.md) · [Checks](check_block_drift.py)

## 1. Which parts of note 10 survive?

* Part A's torus argument works conditional on (A). The coordinate
  cut at an antipodal increment causes no problem for a Neumann
  inequality on an interval. The fixed-torus conclusion follows
  without assuming derivative convergence of the vacuum by
  [E42 §2](E42-barriers.md) and [E43 §3](E43-refresh.md), using
  uniform density comparison and products of circle increments.
  This concerns a standard cosine on each circle. Other Wilson
  embeddings can have secondary peaks even in the fine-time limit.
* The ground-state drift identity and local Poincaré argument of
  §§B1–B2 are sound. The oscillation penalty can be removed (E45).
  The nine rows in §B3 reproduce as grid computations. They do not
  prove a coupling-uniform fraction.
* The proposed §B4 sign fails for ordinary spatial blocks in
  SU(2). The problem occurs for the actual vacuum at any coupling,
  independently of any approximation for the vacuum wavefunction.

## 2. A configuration fixed by magnetic translations and inversion

On a periodic spatial $L^3$ lattice use link matrices in SU(2)
with the radius-two metric of E29. Let
$D(t)=\operatorname{diag}(e^{it},e^{-it})$. Fix
$\theta=2\pi p/q\in(0,\pi)$ and $q\mid L$. Set
$$
       U_i(x)=D\left(\theta\sum_{j<i}x_j\right),\quad i=1,2,3.
$$
Every positively oriented $ij$ square ($i<j$) has holonomy
$D(\theta)$, including at seams. For **any** smooth function $F$
invariant under vertex gauge transformations, translations and
spatial inversion,
$$
                           \nabla F(U)=0 .                     \tag{1}
$$
To see this, use left tangent coordinates. The global diagonal
stabilizer forces each gradient component to be diagonal. A
translation by $a$ adds the constant link angle
$d_i=\theta\sum_{j<i}a_j$. It is undone by the periodic vertex
gauge $D(\sum_i d_i x_i)$ with convention
$U_i(x)\mapsto g(x)U_i(x)g(x+e_i)^{-1}$. This gauge acts trivially
on diagonal link velocities. Thus each directional gradient
component is constant across sites. Finally spatial inversion
takes $U_i(x)$ to $U_i(-x-e_i)^{-1}=U_i(x)$, negating the
corresponding diagonal velocity. Every constant component vanishes.

Both the positive simple Wilson transfer vacuum and the positive
ground state of the spatial Laplacian plus Wilson magnetic potential
inherit these symmetries by uniqueness. Their logarithms satisfy (1).
One may take the ground state before gauge projection since its
positivity and uniqueness imply gauge invariance.

## 3. The boundary force

For a cube $B$ of $b$ cells on each side, $1\le b\le L-2$, let
$S_B$ sum $1-\operatorname{Re}\operatorname{tr}(U_p)/2$ over
the $3b^2(b+1)$ plaquettes contained in the cube. The gradient
uses all links of those plaquettes, including boundary links.
At $U$,
$$
 S_B=3b^2(b+1)(1-\cos\theta),\qquad
 |\nabla S_B|^2=3b(b+1)\sin^2\theta .                         \tag{2}
$$
Interior edge forces cancel. On a link in direction $i$ the
angle derivative divided by $\sin\theta$ is the signed sum
of two differences of boundary indicators
$\mathbf1_{\{x_j=0\}}-\mathbf1_{\{x_j=b\}}$ in local coordinates
$j\ne i$. The cross term sums to zero, leaving $4b(b+1)$
per direction before the metric factor $1/4$. Off-diagonal
derivatives vanish since all square transports are diagonal.

Consequently the proposed inequality
$$
 \langle\nabla\log\psi,\nabla S_B\rangle
              \le -c\beta |\nabla S_B|^2+C
$$
requires $C\ge3c\beta b(b+1)\sin^2\theta$. For fixed $b$
and any threshold strictly below the maximum $6b^2(b+1)$
choose a fixed rational angle sufficiently near $\pi$.
The claim with $c>0$ independent of coupling and $C=o(\beta)$
fails. Even at fixed coupling a block-size-independent $C$ fails
for these unnormalized cubes as $b$ grows at fixed angle.
The same fixed-block argument applies to block averages, with
the obvious scaling in (2). A constant allowed to depend arbitrarily
on coupling and block size could absorb this example.

The displayed field has a stabilizer. For every strict violation
continuity gives an open set of violations with positive vacuum
measure at that finite lattice and coupling. Arbitrarily small
perturbations give regular orbits, for instance by making two
based loop holonomies noncommuting. No uniform probability of
this open set is asserted. A drift testing only strictly interior
links, a boundary error of the indicated size, or a drift after
averaging has different hypotheses.

## 4. Actual uphill motion near one cube

For the isotropic transfer one can go beyond a zero score.
Take $b=1$, $\theta=2\pi/3$, $L\ge6$ a multiple of three, and
$Z=\nabla S_B(U)$. For diagonal variations the full action Hessian
is the curl form times $\cos\theta$ in angle coordinates. Write
$d$ for the ordinary link-to-plaquette coboundary. The angle
direction of $Z$ is proportional to the oriented boundary sum
$w=d^*\mathbf1_B$, where the indicator uses the three positive
orientations. Its squared length is 24 and $\|dw\|^2=144$.
Indeed each of six cube faces has circulation 4 with the chosen
orientation, and the two exterior squares incident to each
nonzero edge contribute $2\|w\|^2$ more. Thus
$$
  \nabla^2 S_{\rm sp}[Z,Z]/|Z|^2=6\cos\theta/4=-3/4 .
$$
[E36 (2)](E36-vacuum.md) gives
$\nabla^2\log\psi[Z,Z]\ge\beta|Z|^2/8$.
By (1) this is the directional derivative of
$\langle\nabla\log\psi,\nabla S_B\rangle$ along $Z$.
It is strictly positive, so the score points **up** the block
action at nearby configurations. This last statement uses the
discrete Wilson transfer. The symmetry obstruction in §§2–3
works for the Hamiltonian as well.
