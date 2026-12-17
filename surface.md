# A collective signal after the color directions scramble

[Map](proof-map.md) · [Corner](corner.md) · [Escape test](escape.md) · [Matrix checks](check_surface.py)

**Result for SU(2).** A sparse refresh obstructs every noncentral
sitewise rotation spread over the faces, simultaneously. Even
with this obstruction, ordinary equilibrium exteriors can transmit
a strong scalar signal. In the order **fixed lattice box, then
weak coupling, then growing boxes**, the lower bound for that
signal tends to 0.320269, above $5/32$. This order does not cover
the physical cutoff limit. It tests whether scrambling alone can
do the job.

## 1. The brick used for the cut

Keep the expansion and midpoint cuts of [collar §1](collar.md).
Inside the enlarged rectangle use the integer vertex brick and
all links with both endpoints in it. Intersect this link set
with each nominal child for the two actual children. The brick
contains the core and its exterior is beyond plaquette range
of the core for large $b$ (the nominal margin tends to at least
four lattice steps). The two-child inequality applies on the
brick with its own end correlation $\rho$. The variance of the
core is bounded by that of the brick even with exterior weight
$1-\rho$, by nesting. Each unweighted actual child cost is
bounded by its nominal child cost. Thus all integrated estimates
still use the original nominal volumes and the same recursion.
The shell masks can depend on the rounding as before.

Write $n$ for the largest side in lattice steps, with aspect ratio
bounded. A positive boundary edge $e=xy$ has $k_e$ containing
walls. Its field $S_e$ is the sum of the $k_e$ unit external
staples, in the convention of [corner §1](corner.md).
The conditional density is proportional to
$$
 \exp\bigg\{\beta\Big(\sum_{p\text{ inside}}\operatorname{Re}P_p+
                 \sum_e S_e\cdot U_e\Big)\bigg\}.
$$
At a fixed exterior act on the free links by
$U_e\mapsto g_x U_e g_y^{-1}$ with $g_x=(r_x,v_x)$ a unit
quaternion. The pushed law has fields $S'_e=g_x S_e g_y^{-1}$.
The rotation may depend on the entire exterior. For nonzero
fields put $V_e=S_e/|S_e|$. Then
$$
 W=\sum_e|S'_e-S_e|^2
   =\sum_{S_e\ne0}|S_e|^2\big((r_x-r_y)^2+
                     |v_x-\operatorname{Ad}(V_e)v_y|^2\big).
$$
Exact invariance is equivalent to $W=0$ by full product support.
The edges with $k_e=1$ connect all vertices on exactly one or
two walls (call this set $\Gamma$). Each face interior is a
connected grid, and vertices on two walls join adjacent interiors.
Cancellations can detach boundary components only on the
remaining lines and corners.

## 2. A uniform estimate over rotations

Let $\ell=\min(\lceil\sqrt\beta\rceil,\lfloor n_{\min}/8\rfloor)$
where $n_{\min}$ is the shortest side. For $\ell$ sufficiently
large there is a deterministic final refresh, costing
$O((1+n/b)^3)$ side-$b$ patches for large $b$, such that from
**every** start, except with probability at most
$C n^3\exp(-c\ell^3)$,
$$
          \sum_{x\in\Gamma}|v_x|^2\le C\beta W
                       \qquad\text{for all }g.                 \tag{1}
$$
The error vanishes, for example, when $\beta\to\infty$ and
$\log n=O(\beta)$. The estimate also holds with this probability
at equilibrium by stationarity. It does not address a pure
center flip, a transformation chosen using free links, or a
signal supported entirely on the remaining skeleton.

**Refresh.** Tile each face interior into three-dimensional
blocks of side counts between $\ell$ and $2\ell$. In each,
pack at least $c\ell^3$ separated sites with a fixed margin
from the block boundaries, using spacing at least six. At each
site take the two tangential positive squares $(1,2),(1,3)$ in
local coordinates. Mark the **outer parallel** link of the second
edge of each square, one step out of the face. Update those two
links jointly. No plaquette meets links of different pairs, so
all pairs are conditionally independent given the rest. Group
whole pairs by the nearest centers on a fixed-offset grid of
pitch $b/2$ covering the shell, retaining only selected links
in each mask. Each mask fits in its side-$b$ cube. The number
of centers is of surface order even when a tile is larger than
a patch. The masks are fixed before observing the field.

**Local obstruction.** Form the two holonomies of the unit
fields $V_e$ based at the site. Given all other links each
marked link enters just one of these holonomies by an isometry
and has conditional density proportional to $e^{h\cdot q}$,
$|h|\le6\beta$. The strip estimate [twist (4)](twist.md) with
$f=1$, applied first to one and then the other, gives probability
at least $3/4$ that each imaginary part has distance at least
$\delta/\sqrt\beta$ from the other's span for a fixed small
$\delta>0$. Independence within a pair is unnecessary.
For a good site the two-loop estimate of [twist §2](twist.md)
bounds $2\delta^2|v_x|^2/\beta$ by the sum of the two squared
holonomy defects on $v_x$. Telescoping around the loops bounds
those by four times their edge costs counted with multiplicity.

**Extension.** A Chernoff bound conditional on the unmarked
links and a union bound give a fixed fraction of good sites
in every tile with the claimed error. On a tile $T$ with good
subset $F$, the grid Poincaré inequality gives
$$
 \sum_T f^2\le C\left(\sum_F f^2+
                \ell^2\sum_{xy\subset T}(f_x-f_y)^2\right)
$$
by subtracting the tile mean and controlling that mean on $F$.
Use $f_x=|v_x|$ and the reverse triangle inequality on each
transport. Since $\ell^2\le4\beta$, summing proves (1) on face
interiors. Attach each two-wall site by one unit-field edge
into an interior, with bounded multiplicity. This completes (1).

**Statistical meaning.** For $\beta\ge1$ the Hellinger affinity
of the original and rotated conditional laws is at most
$\exp(-cW)$. Along linear interpolation of the fields the
second derivative of the log partition function is
$\beta^2\operatorname{Var}(\sum_e(S'_e-S_e)\cdot U_e)$.
Color boundary edges in at most 19 classes with no shared
plaquette in a class. Condition outside the class carrying
most squared weight. Its links are independent and each
one-link covariance dominates $c\beta^{-2} I_4$: for
$H=|h|\ge4$ the axial coordinate $s$ has density proportional
to $e^{Hs}\sqrt{1-s^2}$. Both intervals $H(1-s)\in[1,2],[3,4]$
have mass bounded below by changing variables, giving axial
variance at least $c/H^2$ and transverse variance
$E(1-s^2)/3\ge c/H$. Compactness covers $H\le4$ and
$H\le6\beta$ throughout. Hence the second derivative is at
least $cW$. The log affinity is the midpoint value minus the
endpoint average, proving the assertion. In particular a
rotation with $\sum_\Gamma |v_x|^2\ge\eta n^3$ has affinity
at most $\exp(-c\eta n^3/\beta)$ on (1). This last bound
can be weak when $\beta$ is much larger than the volume of
a face.

## 3. An equilibrium obstruction even for a scalar

Take the cube $[0,n]^4$ in a larger periodic lattice with room
for an exterior layer, and split along time. Use the two spatial
slices $i=\lfloor7n/16\rfloor-1$ and $n-i$ in the exclusive
ends for the centered cut. Put
$$
 \Lambda_n=\frac{8\sin^2(\pi/(2n))}{1-2/n},\quad
 q_n=2\operatorname{arsinh}(\sqrt{\Lambda_n}/2),\quad
 R_n=\frac{\sinh(i q_n)}{\sinh((n-i)q_n)} .
$$
For fixed $n\ge16$, under ordinary equilibrium exteriors,
for every $\epsilon>0$,
$$
 \Pr\{\rho\ge R_n-\epsilon\}\longrightarrow1
                    \quad (\beta\to\infty).                   \tag{2}
$$
Even two conditionally centered **squared lengths** of color
vectors attain at least $R_n^2-\epsilon$ with probability
tending to one. In particular they survive independent changes
of the color frame used at the two ends. The successive limits
of the bounds are
$$
 \frac{\sinh(7\pi\sqrt2/16)}{\sinh(9\pi\sqrt2/16)}
 =0.565923\ldots,\qquad 0.320269\ldots
$$
respectively. Already $R_{32}^2=0.172256\ldots>5/32$.
Stationary sweeps preserve the distribution in (2). Thus in
this regime the whole space fails the mean requirement in
[the escape test](escape.md), regardless of sweep length.
This is an obstruction to extrapolating a cutoff-independent
test from color roughness. It says nothing about (2) uniformly
in $n$ at logarithmic running.

### Why typical exteriors give the same Hessian

At fixed $n$ every plaquette of the brick and a layer around
it tends to identity in probability. Indeed with normalized
Haar and total Wilson deficit $D$, Jensen or relative entropy
gives $\beta E D\le -\log Z\le C|\text{sites}|\log(2\beta)$
by restricting all links to a ball of radius $\beta^{-1/2}$.
Translation invariance bounds each plaquette mean, uniformly
in the containing torus. On a fixed contractible neighborhood,
tree gauge makes all links tend to identity since each remaining
loop is a fixed product of transported plaquettes. Equivalently
the exterior can choose a tree on the outside layer with a
single outward link to each boundary vertex. The tree paths
close with the other external links into fixed loops in that
neighborhood. Hence in these exterior frames all individual
staples tend to identity. The argument needs no estimate at
the fluctuation scale.

Fix **only** interior vertex gauge freedom by a forest in
direction 1 on each internal time slice, rooted on the spatial
wall at coordinate zero, leaving the final link of each such
line free. Lines on spatial walls are untouched. This choice is
local to each slice and preserves product Haar on the remaining
links. When all staples equal one the action minimum has every
boundary edge equal to one and every internal plaquette flat.
The brick is simply connected with connected boundary, so
there is a unique minimum in this gauge. Its Hessian is positive:
a closed real one-form with vanishing boundary restriction is
a gradient constant on the boundary in its potential, and the
forest kills it. In each color the form is
$$
       \sum_p |dA(p)|^2+\sum_e k_e |A_e|^2 .                    \tag{3}
$$
For nearby fields the minimum moves smoothly by invertibility,
and compactness excludes competing minima outside its chart.
In logarithm coordinates, centered at the moving minimum and
scaled by $\sqrt\beta$, the joint law converges in moments to
three independent copies of (3)'s Gaussian. Indeed a uniform
quadratic lower bound in the chart gives Gaussian domination,
the complement is exponentially small and Haar has smooth
positive density there at the minimum. Use bounded principal
logs with any convention at the cut locus. Conditional centering
can replace centering at the minimum. This fixed-dimensional
argument applies along every sequence of fields tending to the
flat ones, giving the claimed in-probability use.

### A mode with the actual boundary penalty

On a three-dimensional slice write $d$ for the vertex gradient,
$C$ for curl and $K_v,K_e$ for diagonal counts of containing
**spatial** walls at vertices and edges. Minimizing out each
temporal link vector $z$ costs
$$
 \min_z\{\|A_{s+1}-A_s-dz\|^2+z^TK_v z\}
       =(A_{s+1}-A_s)^T M(A_{s+1}-A_s),
 \quad M=I-d(d^Td+K_v)^{-1}d^T.
$$
The remaining form is
$$
 \sum_{s=0}^n A_s^T B A_s+
 \sum_{s=0}^{n-1}\|A_{s+1}-A_s\|_M^2+\|A_0\|^2+\|A_n\|^2,
 \qquad B=C^TC+K_e .
$$
Both $M$ and $B$ have kernel the gradients of potentials zero
on the spatial boundary, by the minimization and the closed-form
argument above. Work on that quotient, retaining full endpoint
variables for the last two penalties.

Take a lowest generalized mode $Bv=\lambda Mv$, $v^TMv=1$.
To bound $\lambda$ test with a field $f$ only along direction 1,
constant along each such line with value
$\sin(\pi x_2/n)\sin(\pi x_3/n)$. Then
$f^TBf=8\sin^2(\pi/(2n))\|f\|^2$. The divergence $d^Tf$ lives
on the two end walls with squared norm $2\|f\|^2/n$. In the
variational formula for its inverse-Laplacian cost, the wall
penalty alone bounds that cost by this squared norm. Hence
$f^TMf\ge(1-2/n)\|f\|^2$, proving $\lambda\le\Lambda_n$.

### Leaving the time boundaries free

For $X_s=v^T M A_s$ condition on both endpoint slices. In
$M$-orthonormal mode coordinates the residual chains decouple.
This chain has interior precision diagonal $2+\lambda$ and
off-diagonal $-1$. Write $q=2\operatorname{arsinh}(\sqrt\lambda/2)$,
$a=\sinh((n-i)q)/\sinh(nq)$, $b'=\sinh(iq)/\sinh(nq)$.
The two conditional means are $aX_0+b'X_n$ and $b'X_0+aX_n$.
Inverting the tridiagonal chain (or solving the two homogeneous
recurrences on either side of a unit source) gives residual
correlation $b'/a\ge R_n$ by monotonicity in $q$.

The endpoint cross covariance is positive semidefinite. Indeed
integrate out the kernel at each endpoint separately, then the
interior. The two identical diagonal precision blocks are $D$,
and the off-diagonal block is $-F$, with $F$ positive diagonal
in mode coordinates by the positive first-to-last Green entry
of each Dirichlet chain. The cross covariance is
$((D-F)^{-1}-(D+F)^{-1})/2\succeq0$. Consequently the two means
have correlation at least $2ab'/(a^2+b'^2)\ge b'/a$ by equal
endpoint variances. Adding independent residuals preserves the
lower bound. This proves (2) using the indicated linear functional
of the gauge-fixed slice logs in a common exterior frame.

Finally collect the three conditionally centered components
of this functional into one vector per end. Changing the exterior
tree's root frame acts by a common rotation, and each squared
length is invariant even under separate rotations of the
resulting vectors. Wick's identity squares the component
correlation for these lengths squared in the Gaussian limit.
Fourth moment convergence justifies passage back to Wilson.
The observables can use the known exterior, as allowed by the
conditional end test. They need no matching of color axes.

[The matrix check](check_surface.py) builds the spatial incidence
matrices, verifies the kernel and trial estimates, and independently
assembles all four-dimensional plaquette contributions for sides
three and four. It checks the Schur complement and the free
endpoint correlation against direct inversion, and the pinned
endpoint correlation against the Dirichlet formula.
The larger sizes evaluate the analytic bound only. No simulation
of a continuum trajectory enters these numbers.

## 4. Can moving the cut fix this?

For symmetric children of length fraction $t>1/2$, in the limit
of negligible collar fraction, the same uniform iteration needs
$t^2(2t/(1-r))^4<1$, or $r<1-2t^{3/2}$. Already $t\ge2^{-2/3}$
makes this impossible. In the remaining interval take
$i=\lfloor(1-t)n\rfloor-1$. The successive-limit scalar bound
from §3 becomes
$$
 S(t)=\left(\frac{\sinh((1-t)\pi\sqrt2)}
                       {\sinh(t\pi\sqrt2)}\right)^2.
$$
It exceeds the allowed value **throughout**. Both quantities
decrease, so compare the right endpoint for the signal with
the left endpoint for the threshold.

| Child fraction | Scalar lower bound exceeds | Threshold below |
|---|---:|---:|
| 0.50 to 0.56 | 0.32 | 0.30 |
| 0.56 to 0.59 | 0.18 | 0.17 |
| 0.59 to 0.61 | 0.12 | 0.10 |
| 0.61 to 0.63 | 0.08 | 0.05 |

For an exact check, increase $\pi\sqrt2$ to $9/2$ (the ratio
decreases since $x\coth x$ increases), truncate the positive
sinh series after degree 15 in the numerator and add an upper
bound on the remaining tail in the denominator. The tail is
at most the degree-17 term divided by $1-x^2/(18\cdot19)$.
[The script](check_surface.py) verifies the table with rational
arithmetic. This excludes optimizing the single common cut
fraction and common correlation bound in this regime. A different
iteration weighting shapes or test functions is outside this test.
