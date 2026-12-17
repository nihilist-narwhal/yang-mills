# E28. Many low states on growing cubes in the neutral sector

[Transfer comparison](E26-barrier.md) · [Fixed-size count](E27-count.md) · [Proof map](proof-map.md)

**Result.** For four-dimensional SU(2) Wilson transfer on a spatial
periodic cube of side $L\ge2$, there are absolute constants $A,C,c>0$
such that for $\beta\ge A L^{16}$, the gauge-invariant sector with
zero electric center flux has at least
$$
 \left\lfloor c\,L^3\beta^{1/8}/\sqrt{\log\beta}\right\rfloor
 \quad\text{states with}\quad
 -\log(\lambda_j/\lambda_*)\le C L^3\beta^{-1/4}.                \tag{1}
$$
Count multiplicities, including the ground state. This weaker count
than E27 works at a **shrinking** energy and on growing cubes.
It implies that even center-projected purity goes to zero for
$s=O(L)$ along any weak-coupling sequence in this regime.

The two useful tricks are a convex correction to the oscillator
energy at singular curl matrices, and averaging the **squares** of
localized wave functions to restore gauge symmetry. We use E26's
notation $V=L^3$, $\delta=\beta^{-3/8}$, $\eta=\beta^{-1/4}$.

## 1. A global upper bound, including the nearly central region

We claim
$$
                       \log\lambda_*\le -h_0+C V\eta .          \tag{2}
$$
In E26 §4 the band was needed to approximate a chart center $w$
by a flat field to first order. Here there is no band. Write
$D_w$ for the full ambient plaquette derivative in left coordinates
and $h(D)=\sum_j\operatorname{arsinh}(a_j(D)/2)$ for its singular
value cost. The chart bound (5) of E26 before comparison to $D_q$
gives local log norm at most $-h(D_w)+CV\eta$ for every center
with plaquette chords at most $10\delta$. Others are negligible.
It remains to bound $h(D_w)$ from below.

For any two such matrices $D,D'$ of the same dimensions,
$$
 h(D')\ge h(D)+\langle G_D,D'-D\rangle_{\rm HS}
                  -C\|D'-D\|_{\rm HS}^2,                       \tag{3}
$$
where $G_D$ is obtained by replacing each positive singular value
by $1/\sqrt{4+a^2}$ and zeros by zero. Indeed
$f(t)=\operatorname{arsinh}(|t|/2)+Ct^2$ is convex for large
absolute $C$. For symmetric matrices the trace supporting inequality
follows by summing scalar supporting inequalities between eigenvalues,
weighted by squared overlaps of eigenvectors. Apply to the symmetric
off-diagonal dilation of $D$, choosing subgradient zero at zero.
Divide by two and expand the quadratic correction to get (3).
In particular $\|G_D\|_{\rm HS}\le C\sqrt V$, and $G_D$ shares
the left-right orthogonal symmetries of $D$.

Gauge as in E26 §4. Up to $C L^2\delta$ per link, $w$ has identity
off seams and three rooted values $H_i$ on seams, with imaginary
cross products bounded by $C L^2\delta$. Write $\rho=L^2\delta$
and $m=\max_i|\operatorname{Im}H_i|$.

* If $m\le\sqrt\rho$, approximate the $H_i$ by their nearest
  center elements.
* Otherwise choose the axis of the largest vector. Project the
  others onto the quaternion plane spanned by one and this axis
  and normalize. The discarded perpendicular components have size
  at most $C\rho/m\le C\sqrt\rho$, and normalization changes
  the projected vectors by $O(\rho)$.

Let $q$ use these new values on seams and identity elsewhere.
It is flat. In left log coordinates about $q$, the displacement
to $w$ is a sum of a field $v$ of size $O(\sqrt\rho)$ per link
and a remainder of size $O(\rho)$ per link. In the second case
$v$ is perpendicular to the chosen axis in color, since multiplying
a perpendicular quaternion by a unit in the axial plane preserves
that perpendicular plane. In the first case $v$ can have any
direction. In either case $v$ averages to zero under global
conjugations fixing $q$ (the axial circle or all of SU(2)).

Taylor expansion on incident links gives
$D_w-D_q=D'_q[v]+R$ with $\|R\|_{\rm HS}\le C\sqrt V\rho$ and
$\|D_w-D_q\|_{\rm HS}^2\le CV\rho$. The scalar linear form
$\langle G_{D_q},D'_q[v]\rangle_{\rm HS}$ is invariant under
the indicated conjugations by equivariance. It therefore vanishes
by averaging. Applying (3) yields
$$
 h(D_w)\ge h(D_q)-CV\rho\ge h_0-CV\rho.
$$
Since $\rho/\eta=L^2\beta^{-1/8}\le A^{-1/8}$, E26's relative
localization bound gives (2). Using the Lipschitz estimate alone
on this nearly central region would cost $O(V\sqrt\rho)$.

## 2. A family of narrow, physical trial states

For a flat field $q_\theta$ take all links trivial except one seam
with value $\exp(\mathbf k\theta)$, $0\le\theta\le1/4$. It has
adjoint twist $2\theta$ in that direction. Uniformly,
$$
 0\le h(q_\theta)-h_0\le C\theta/L .                            \tag{4}
$$
Indeed the Fourier grid sum of E26 §3 has absolute bound
$(C/L)\sum_{m\ne0}|m|^{-4}\min(1,|m|^2\theta^2)$, which is
$O(\theta/L)$ by splitting at $|m|=1/\theta$.

Repeat E26 (4)'s Gaussian lower trial at $q_\theta$ in left log
coordinates. The proof there applies verbatim because the plaquettes
are identity, all Taylor constants are uniform, and the singular
basis is used only for variance and spectral bounds. This time
restrict **every link** to geodesic radius
$r=K\delta\sqrt{\log\beta}$ around the chosen link for a sufficiently
large absolute $K$. Each scaled Gaussian coordinate has variance
$\le C/\eta$ and $\sqrt\beta\,\delta=1/\sqrt\eta$, so the additional
loss of joint probability is $O(V\beta^{-2})$ by Gaussian tails.
Normalize to get a nonnegative trial $f_\theta$ with
$$
 \langle f_\theta,T f_\theta\rangle
 \ge e^{-h(q_\theta)}(1-C V\eta).
$$

Let $\mathcal G$ be the compact product of site gauge rotations and
the three seam flips, acting by measure-preserving maps commuting
with $T$. Use probability Haar to set
$$
 g_\theta(x)=\left(\int_{\mathcal G} f_\theta(ax)^2\,da\right)^{1/2}.
$$
It is a unit vector in the neutral physical sector. Cauchy–Schwarz
gives $g_\theta(x)g_\theta(y)\ge\int f_\theta(ax)f_\theta(ay)\,da$.
Positivity of the unprojected kernel and invariance show that the
Rayleigh quotient can only increase. The support is still contained
in the invariant event
$$
 |J(x)-\theta|\le Lr,\qquad
 J(x)=\arccos|\operatorname{Tr}H(x)/2|
$$
for one specified straight winding line in that direction. Indeed
$J$ is the geodesic distance of its product to the center, and
product distance is at most the sum of link distances.

## 3. Pack and apply min–max

Space the $\theta$ values $4Lr$ apart between zero and
$L V\eta\le1/4$, increasing $A$ if needed. There are at least
$c V\beta^{1/8}/\sqrt{\log\beta}$ such values. Their invariant
supports are disjoint. By (2), (4) and §2 each normalized diagonal
entry of $T/\lambda_*$ on these states is at least $1-CV\eta$.

Between distinct supports $|J(x)-J(y)|\ge2Lr$, forcing
$d(x,y)^2\ge c Lr^2$ by geodesic-chord comparison and
Cauchy–Schwarz on the line. Insert the weight in E26 (2) with
$t=1/4$. The weighted kernel is positive semidefinite by Gaussian
restriction, so the off-diagonal entries divided by $\lambda_*$
are at most
$$
                       2^{6V}\exp(-c\beta Lr^2).
$$
Even summing the whole row costs $o(V\eta)$ uniformly as
$\beta\to\infty$ in the stated range since
$\beta Lr^2=K^2 L\beta^{1/4}\log\beta$ and $L\le(\beta/A)^{1/16}$.
Increasing $A$ again ensures the lower eigenvalue bound on the
whole span. Min–max and a logarithm give (1).

If there are $m$ such states then the largest neutral thermal weight
is at most $\exp(CsV\eta)/m$, hence so is neutral purity. At
$s=O(L)$ the numerator stays bounded and $m$ diverges. The same
upper bound holds for full purity. No continuum inference follows
without reaching larger volumes and converting energies to physical
units. These trial states use a global winding line even though
they are center invariant. Local visibility at fixed physical
support would require additional work.
