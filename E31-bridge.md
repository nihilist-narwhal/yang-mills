# E31. Three transfer steps without a volume factor

[Purity test](E21-pairing.md) · [Gauge curvature](E29-ward.md) · [Transfer](E30-transfer.md) · [Checks](check_ward.py)

**Goal.** Compare two ends of an interacting transfer without
estimating the extensive ground energy, counting all states, or
requiring a bare single-slice action to stay convex. Here is a
finite-volume criterion and a recursion for a sufficient input.
The remaining question is whether it contracts at a bounded physical
stride as spatial volumes and the cutoff grow.

Choose a stride $s$ in integer lattice units. Let $K=T^s$ have a
continuous strictly positive symmetric kernel on a compact slice
space with full-support probability reference and positive
semidefinite transfer. The physical Wilson kernel uses gauge
projection, so it is separately gauge invariant. For exterior
slices $a,b$ form
$$
 J_{ab}(dx\,dy)\ \propto\ K(a,x)K(x,y)K(y,b)\,dx\,dy .
$$
Let $\rho$ be the supremum over $a,b$ of the maximal correlation
of $x,y$ under $J_{ab}$, the largest correlation between any two
square-integrable nonconstant functions of the separate slices.
Then the lattice transfer gap obeys
$$
 \boxed{\qquad\rho<1/2\quad\Longrightarrow\quad
 m\ge s^{-1}\operatorname{arcosh}(1/(2\rho)).\qquad}          \tag{1}
$$
At $\rho=0$ there are no positive subleading eigenvalues.
Uniformity in spatial volumes is needed. E21 instead bootstraps
from one spatial box and charges the number of states.

## 1. Why one half is the sharp threshold

On a periodic path with $n\ge5$ stride steps use the measure
proportional to $\prod_i K(x_i,x_{i+1})$. Write $P_i$ for conditional
expectation given all slices other than $i$, $D_i=I-P_i$,
$A=\sum_iD_i$. For nonneighbors $D_i,D_j$ commute and their
cross form is nonnegative. For neighbors, condition on all other
slices. Their joint law is $J_{ab}$.

On this conditional space remove constants. The two ranges of the
conditional expectation projections are the centered one-coordinate
subspaces. The norm of their sum of projections is at most $1+\rho$,
by squaring the addition map from their Hilbert direct sum and
using the correlation bound on its cross term. Thus
$(D_i+D_j)^2\ge(1-\rho)(D_i+D_j)$ including constants. Expanding
and summing over edges of the cycle gives
$$
 A^2\ge(1-2\rho)A .
$$
Only constants are killed by $A$, by strict positivity and
equivalence to product measure. The spectral theorem gives variance
control with constant $1-2\rho$.

For a centered unit eigenfunction of the vacuum chain at stride
$s$ let $r=e^{-sm}\in(0,1)$ be its ratio. Test the variance
inequality with a sum of $k$ successive copies of this function.
Take periodic length $n\to\infty$ for fixed $k$, using the positive
simple transfer top. Variance per term tends as $k\to\infty$ to
$(1+r)/(1-r)$. The energy per term is at most the squared error
from the predictor $r[f(x_{i-1})+f(x_{i+1})]/(1+r^2)$, hence at
most $(1-r^2)/(1+r^2)$. This gives
$$
 1-2\rho\le (1-r)^2/(1+r^2).
$$
Rearranging proves (1). The lower bound $\rho\ge r/(1+r^2)$
also holds trivially when $\rho\ge1/2$.

For a binary chain with transition $(1+rxy)/2$ at stride $s$,
$x,y=\pm1$, each conditional $2\times2$ table has correlation
$r/(1+r^2)$ by the determinant formula. This gives equality at
every mass. For any finite product of independent chains $\rho$
is exactly the largest factor value. Indeed at fixed endpoints the
conditional expectation operators tensorize and the largest
nonconstant singular value is the largest individual one. The
criterion works unchanged for arbitrarily many such bits while
their periodic purity goes to zero.

## 2. A nonperturbative recursion for gauge curvature

Work on a simple spatial torus with three spatial directions and
the E29 metric. Write $c_*=5/6$. Set
$$
 \begin{aligned}
 A_s &= c_*-\sup_{a,x,b}\lambda_{\max}^{\rm hor}
       \nabla_x^2\log[K(a,x)K(x,b)],\\
 B_s &= \sup_{x,y}\|\nabla_x\nabla_y\log K(x,y)\|_{\rm op}.
 \end{aligned}
$$
Here horizontal means orthogonal to the site gauge directions,
and the operator norm is between spatial tangent spaces. Use smooth
strictly positive kernels. These definitions are unchanged by scalar
normalization, and the estimates use no trace over spatial modes.
If $A_s>0$, then
$$
 B_{2s}\le B_s^2/A_s,\qquad A_{2s}\ge A_s-2B_s^2/A_s.          \tag{2}
$$

Indeed the midpoint law proportional to $K(x,z)K(z,y)$ satisfies
the invariant Poincaré inequality with constant $A_s$ by E29.
Differentiating the log of the convolution gives the mixed derivative
as the covariance of the two endpoint scores under this law. Each
score along a unit endpoint direction is an invariant scalar in $z$
with gradient bounded by $B_s$. The covariance thus costs at most
$B_s^2/A_s$. Each pure second derivative is the expected pure
second derivative plus a variance with the same bound. For two
neighbors of the same site take the two expectations together
and use the definition of $A_s$ before paying the two variances.

In fact if $B_s<A_s/2$, the conditional correlation in §1 is at
most $B_s/A_s$. The $x$ marginal of $J_{ab}$ has invariant
Poincaré constant at least $A_s-B_s^2/A_s$ by the same
differentiation, this time integrating out only $y$. For invariant
$g(y)$,
$$
 |\nabla_x E[g(y)\mid x]|^2\le
 (B_s^2/A_s)\operatorname{Var}(g(y)\mid x)
$$
by differentiating and testing against a unit direction. Apply the
marginal inequality and total variance to obtain
$\operatorname{Var}(E[g\mid x])\le(B_s/A_s)^2\operatorname{Var}g$.
Noninvariant parts cannot increase the correlation by independent
gauge symmetry. Thus (1) applies. Equivalently if
$A_s/(2B_s)=\cosh u>1$, (2) guarantees
$A_{2s}/(2B_{2s})\ge\cosh(2u)$.

The recursion is exact for a scalar Gaussian oscillator with
symmetric transfer kernel proportional to
$\exp[-c((x^2+y^2)\cosh u-2xy)/(2\sinh u)]$, using Euclidean
curvature zero. Here $A=2c\coth u$, $B=c/\sinh u$ and the ratio
recovers the time exponent. This noncompact example is a direct
calculation.

## 3. Why the new criterion can still fail

**A hostile example with a uniform positive gap.** For each integer
$s\ge1$ join a top vertex $a$ to a bottom vertex $b$ by two disjoint
corridors of length $3s$. Give each vertex at height $k$ above $b$
stationary weight proportional to $4^{-k}$. On each edge move
down with probability $1/4$ and up with probability $1/16$. Hold
with the remaining probability. This is reversible and at least
half lazy, hence has nonnegative spectrum.

Its ordinary gap is bounded below uniformly in $s$. Indeed $b$
has stationary mass greater than one half. For any set of mass at
most one half, in each nonempty corridor (including the shared top)
take the lowest occupied vertex. Its downhill edge leaves the set.
All set mass along that corridor is at most $4/3$ times that vertex
mass by a geometric sum. Summing counts the shared top at least
once and uses distinct downhill edges. Conductance is at least
$3/16$, so the reversible Cheeger bound gives gap at least $9/512$.

Replace the transition $P$ by $(1-\epsilon)P+\epsilon\mathbf1\pi^*$
to make it strictly positive. It preserves reversibility and only
improves the gap. The symmetric kernel is the transition density
relative to $\pi$. Yet as $\epsilon\downarrow0$ the bridge from
$a$ to $b$ over $3s$ steps is forced to travel down a single
corridor with equal probability for each choice. The two interior
stride readings agree on the corridor bit, so $\rho\to1$. Taking
$\epsilon=4^{-6s}$ works even as $s\to\infty$: the probability of
any refresh is at most $3s\epsilon$ while the two direct paths have
total probability $2(1-\epsilon)^{3s}4^{-3s}$.

Two distinct issues remain. The curvature version can fail on
exceptional fields even if the conditional correlations are small.
And a uniform conditional correlation bound can fail even when the
unconditioned chain has a good gap. The first calculation to try
on a proposed physical block is the centered **operator** response
of the two middle slices. This avoids an extensive error from the
outset. The needed bound on the interacting Wilson bridge is open.
