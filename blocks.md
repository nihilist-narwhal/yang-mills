# A neighborhood as one measurement

[Proof map](proof-map.md) · [Separated questions](adaptive.md) · [Free curl geometry](tensor.md) · [Checks](check_blocks.py)

**What needs to shrink?** Imagine reading a dense slice one neighborhood
at a time. Count the new information about a distant region after
everything already read. If each successive shell around the new
neighborhood removes enough of its remaining dependence, the number
of neighborhoods is affordable. Empty gaps between readings would
then be unnecessary.

* 🟢 **Wilson, short scales.** An entire cube of links of side $k$
  has mutual information at most
  $C[(k/R)^8+R^4\log\beta/\beta^{1/10}]$ with the field outside
  a box of side $4R$. This includes every joint decoder and has
  no factor counting the links on the first term. Even arbitrary
  subsets of the usual noisy readings in the intervening region
  can be included in the history, at a stated extra cost (§§1–3).
* 🟢 **A comparison model, all scales.** For a four-dimensional
  Gaussian curl with three colors, a whole noisy spatial slice of
  overlapping bounded local singlet measurements has mutual information
  $O_\epsilon(N^{-5+\epsilon})$ with all curls a fixed physical
  distance away. This is a massless control. The proof uses contraction
  **after conditioning on earlier readings** (§§4–5).
* 🔴 **Open for the full Wilson slice.** The Wilson comparison
  error grows with $R$. The shell test in §4 needs information
  across scales up to a power of $N$, the lattice side. Neither
  a uniform convexity assumption for Wilson nor a positive physical
  mass is inferred.

## 1. Charge the joint response, including every decoder

Use the isotropic four-dimensional SU(2) Wilson torus with product
probability Haar and potential $V=1-\operatorname{Re}U$ in unit
quaternion conventions. Assume large $\beta$, even side
$N\ge\max(\log\beta,n^2)$, $n=\lfloor\beta^{1/10}\rfloor$.
Use the site-reflection moment bound of [box.md §1](box.md):
$E\exp(\beta V_p/8)\le C$. The proof there uses an even number
of cells and the nonwrapping temporal gauge estimate, so also
works on an even nondyadic side. All distances in this note are
lattice steps.

Take a central vertex cube of side $k$ inside a box of side
$4R$, $8\le R\le n/32$, $2\le k\le c_0 R$ for a sufficiently
small absolute constant $c_0$. Let $A$ be all its internal raw
links, $S$ the tangential surface links of the larger box, and $D$
all links except those touching a strictly interior vertex of
the larger box. In nats we claim
$$
 I(A;D)=I(A;S)\le C\left[(k/R)^8+R^4\log\beta/n\right].       \tag{1}
$$
The equality is Wilson screening. We first prove the essential
dimension-free estimate for the Gaussian reference used in §2.

### Why the number of inner links drops out

On the exact curls of a larger free box use a standard Gaussian
in each of three colors. Write $P$ for the one-color curl projection.
Use $V_A,V_S$ for the one-color spans of the projected face
coordinates in the inner cube and on the larger box surface.
Assume clearance at least $R$ to the free boundary. For
$K=\Pi_{V_S}|_{V_A}$, [tensor.md §1](tensor.md) proves an operator
norm bound. Here we need the **sum of squared singular values**:
$$
 \|K\|_{\rm HS}^2\le C(k/R)^4.                                \tag{2}
$$
Indeed, take an orthonormal basis $h_j$ of $V_S$. By the uniform
local whitening estimate [patch.md (5)](patch.md),
$\sum_j\|\Pi_{V_A}h_j\|^2\le C\sum_{p\in A}\sum_j|h_j(p)|^2$,
where $p$ runs over inner faces. For each face the inner sum is
the squared norm of the **single** evaluation functional on $V_S$.
It is at most $CR^{-4}$ by the harmonic interior bound of tensor.md.
This is where one must sum over $j$ before using that bound.
There are at most $C k^4$ faces. This proves (2).

Write $t=3\|K\|_{\rm HS}^2$, and take $c_0$ so $t<1/2$.
A centered color-invariant inner measurement has no first Gaussian
chaos. On chaos $l$ the projection to the surface variables is
the symmetric power of $K\otimes I_3$, with squared Hilbert–Schmidt
norm at most $t^l$ by comparison with the full tensor power.
The chi-square divergence of joint data from their independent
product is exactly the squared Hilbert–Schmidt norm of conditional
expectation on centered functions. Expand the joint density relative
to the marginals in orthonormal product bases, or first use finite
partitions and increase them. Restricting to all invariant inner
functions therefore costs at most
$$
                 \sum_{l\ge2}t^l\le2t^2\le C(k/R)^8.            \tag{3}
$$

This applies to raw links in the reference with independent vertex
frames described next. The spanning tree includes a tree inside
the inner cube and a separate surface tree. Each inner chord
is determined by the inner curls via filling, and each surface
chord by the surface curls since the boundary is a cubical
three-sphere. After averaging the independent inner vertex frames,
*every* inner test becomes invariant under simultaneous color
rotation. Conjugating every chord can be absorbed in those Haar
frames. The reference root is outside the two regions. Averaging
the surface frames separately is another contraction. Thus (3)
holds for the whole raw pair. No independent color rotation at
each face was assumed.

## 2. Transfer with an entropy error

Here is a version of the comparison in [patch.md](patch.md)
that avoids a discarded chart branch and permits a larger
auxiliary cube. The improved range is useful, although still
only logarithmic in the physical cutoff under logarithmic running.

In a vertex cube $B$ of side $n$ choose a tree of diameter $Cn$.
We will require $J\ge c(n/R)^4$ disjoint copies of the $4R$
box, with the two local trees of §1, all away from the boundary
of $B$. To see this is possible, reserve disjoint cells of side
$8R$, place one box in each center, and leave the intercell
grid connected. Inside a box take breadth-first surface and
inner trees of diameter $O(R)$, connect by a shortest path,
and attach all remaining vertices by a breadth-first forest
rooted on this union. Outside the boxes, coordinate paths can
detour around every box met at cost $O(R)$ per box, crossing
$O(n/R+1)$ boxes per straight run (or travel along the free
cell corridors). Choose a breadth-first tree there with root
outside and attach each box by just one edge. Round the packing
down, retaining the stated constant fraction.

Use scaled principal logarithms $x=\sqrt\beta\log U$ on
tree-gauge chords, zero on tree edges, and keep the independent
Haar frames. Write $e=\beta^{-1/2}$, $d$ for linear curl, and
$\gamma$ for the Gaussian density proportional to
$\exp(-\|dx\|^2/2)$ on those coordinates, with the same frames.
The linear map $d$ on the tree slice is one-to-one with range
all exact curls. Let $c_\beta$ denote the constant Haar chart
factor per chord, and
$Z_G=c_\beta^{\#\text{chords}}\int\exp(-\|dx\|^2/2)\,dx$,
where the integration symbol refers to chord Lebesgue measure.

**Action comparison in expectation.** Each chord closes a loop
of length $O(n)$. Sliding it onto successive low faces fills
it with at most $Cn^2$ elementary faces counted with multiplicity.
By the moment bound and the group triangle inequality,
$\|x_l\|_{L^j(\mu)}\le C_j n^2$ for each fixed $j$, where $\mu$
is the actual torus law. For a plaquette with incident scaled
vectors of total norm $M$, Taylor expansion of its quaternion
product to first order and $V(U)=|1-U|^2/2$ give
$$
 \left|\beta V(U_p)-\tfrac12|(dx)_p|^2\right|
        \le C(e M^2 |(dx)_p|+e^2 M^4).
$$
The product error before dividing by $e$ is bounded by
$C e^2 M^2$ globally, by differentiating along the product
of one-parameter subgroups. Also
$|(dx)_p|\le\sqrt{2\beta V(U_p)}+CeM^2$.
Thus the expected absolute difference per face is at most
$C(e n^4+e^2 n^8)\le C/n$. The same difference bound holds
under $\gamma$, since each curl coordinate has variance at
most one and the same fillings give chord standard deviations
at most $C n^2$.

**Lower bound for the torus partition function.** Pack the
torus with $M_0=\lfloor N/n\rfloor^4$ translates of $B$.
The remaining links number $O(M_0 n^3)$ since $N\ge n^2$.
We claim
$$
          Z_{\rm torus}\ge Z_G^{M_0}\exp(-C M_0 n^3\log\beta).
                                                                    \tag{4}
$$
Use Gaussian coordinates on each box, splitting the underlying
standard normal vector into the span of all boundary chord
coordinates and its independent orthogonal complement. Require
the first part to have Euclidean norm at most
$c/(\sqrt\beta n^2)$. Its dimension is $O(n^3)$ so this costs
at most $Cn^3\log\beta$ in negative log probability by a small
cube bound. All boundary chords then have $|x_l|\le1/(4\sqrt\beta)$.
On this restriction every chord still has moments bounded by
$C_j n^2$ in $L^j$, and every face curl by $C_j$, since the
restricted part has norm below one and the other part is unchanged.
The further restriction $e|x_l|\le 1$ on *all* chords costs
probability less than $1/2$ in discarded mass by a Gaussian
union bound. These moment bounds persist up to fixed constants.

On this restricted set the log of the nonconstant Haar Jacobian
per chord is between $-Ce^2|x_l|^2$ and zero by the sine formula.
The action comparison and Jensen thus give an integral at least
$Z_G\exp(-Cn^3\log\beta)$ per box, also requiring the boundary
vertex frames within $1/(4\beta)$ of identity at that same order
of cost. Boundary raw links are now within $1/\beta$ of identity.
Restrict all links outside the boxes to that ball too. Every
remaining plaquette uses only these or boundary links, and its
action costs $O(1/\beta)$. This proves (4).

**Entropy per translated box.** In the principal chart of each
box, compare the full torus law to the product of its Gaussian
references and remaining Haar variables. The log density ratio
is bounded above by $M_0\log Z_G-\log Z_{\rm torus}$ plus the
sum of the within-box action differences. The omitted actions
are nonnegative and the nonconstant Haar Jacobians are at most
one. The actual expectation bound above and (4) give total
relative entropy $O(M_0 n^3\log\beta)$. By entropy subadditivity
and translation invariance the entropy of a single box relative
to $\gamma$ with frames is at most $Cn^3\log\beta$.

Use the whitened projection entropy inequality of
[patch.md (6)](patch.md) on the disjoint $4R$ boxes. Their trees
are included in the large tree, so each box's raw links can be
recovered from its linear curls and its own frames. The sum of
their divergences to their respective Gaussian references is at
most $Cn^3\log\beta$. By averaging and projecting to $A,S$,
at least one copy gives a reference $G$ with
$$
               D_{\rm KL}(P_{AS}\Vert G_{AS})
                   \le C R^4\log\beta/n .                    \tag{5}
$$
The true marginal is common by translation, and (3) holds
uniformly at the selected copy. This argument does not need
an estimate uniform in imposed boundary values.

**Why the error stays linear in entropy.** Let $P=P_{AS}$,
$G=G_{AS}$, and $G_0=G_A\otimes G_S$. By the entropy
variational inequality applied to $\log(dG/dG_0)$,
$$
 I_P(A;S)\le D(P\Vert G_0)
 \le 2D(P\Vert G)+\log(1+\chi^2(G\Vert G_0)).
$$
One can first apply this on finite partitions before taking the
supremum. Equations (3) and (5) prove (1). Using only total
variation closeness would not justify this entropy bound.

## 3. Put the neighboring readings back

Let $B$ be any variable generated by $D$ and let $T$ contain any
fixed subset of previous noisy readings on one or two spatial
cuts, plus any exterior data. Use independent Gaussian noise of
standard deviation $\sigma$ per distinct trace, as in
[noise-loops.md](noise-loops.md). Let $W$ be any fresh reading of
$A$, including $A$ itself. Then
$$
 I(B;W\mid T)\le
 C\left[(k/R)^8+R^4\log\beta/n+R^3/(\beta\sigma)^2\right].      \tag{6}
$$
Indeed reveal the exterior, include all the sensor noises used
to generate exterior-only readings as independent extra exterior
variables, and call the remaining previous noisy readings $T_0$.
Their number is at most $C R^3$. Then
$$
 I(B;W\mid T)\le I(A;B,T)\le I(A;D)+I(A;T_0\mid D).
$$
The last term is bounded by the information in $T_0$ about the
entire field conditional on $D$. Compare each conditional output
to an independent Gaussian centered at one. The cost is at most
$\sum_i E(1-Q_i)^2/(2\sigma^2)$ by the entropy chain rule.
Each expectation is $O(\beta^{-2})$ by the exponential moment
and $1-s(PP'^{-1})\le2(V(P)+V(P'))$. Nothing requires conditional
independence of the previous answers given the target. The bound
also permits any processing or adaptive inspection of this fixed
pool of previous answers. It does not grant the raw field-dependent
selection labels of sparse.md.

For fixed $\sigma>0$ the last cost is dominated by the entropy
error. In particular (6) tends to zero for $k=\lfloor\beta^\kappa\rfloor$,
$R=\lfloor\beta^\alpha\rfloor$, $0<\kappa<\alpha<1/40$.
As an illustration take $k$ of order $\beta^{1/100}$ and $R$
of order $\beta^{3/200}$. The bound is $O(\beta^{-1/25}\log\beta)$.
These are asymptotic estimates with no useful finite constants claimed.

**Merging rule.** If many touching patches fit in that $k$-cube,
include their entire transcript as $W$ and charge (6) once.
An algorithm may see $T$ when deciding how to use $A$ since
the bound uses conditional data processing. This also sums all
the successive conditional gains of that transcript by the chain
rule. The enclosing cube must be specified independently of the
field. For several predetermined groups, add (6) per group if
earlier groups give noisy readings only and the target stays far
from every group. For adaptive separated choices of whole raw
cubes one can instead use (1) and the fresh-prefix argument of
[adaptive.md §1](adaptive.md). A naive sum over $O((N/k)^3)$
groups at $\beta\asymp\log N$ does not vanish.

## 4. A test that would cover the dense slice

Here is a separate route to handling adjacency without summing
the short-scale error in (6). Order every distinct sensor on one
slice once, arbitrarily but deterministically. Let $T_i$ be all
previous noisy answers and $Y_i$ the next. Take a common target
$D_*$ supported outside a fixed physical collar of the slice.
Write $E_t$ for the posterior given $T_i=t$. The fixed history
multiplies the field density by a product of local factors.
Thick cubical shells wider than the largest sensor support still
screen their two sides for the posterior Wilson law. Indeed every
plaquette and every observed likelihood involves variables on
at most one of the open sides after fixing the shell.

Use nested shells $S_j$ about sensor $i$ at radii
$r_j=r_0 L^j$, $1\le j\le J$, with fixed $L>1$, fixed sufficiently
large $r_0$, constant thickness and rounding to lattice steps.
Stop with $r_J$ a sufficiently small fixed multiple of $N$
up to a factor $L$. Set $S_0$ equal to the local inputs.
For fixed history, let $\rho_j(t)$ be the $L^2$ operator norm of
conditional expectation from centered invariant functions of
$S_{j-1}$ to functions of $S_j$. Only invariance under the relevant
gauge or common color group is used. The posterior respects that
symmetry, so the output stays invariant. Put
$P_i(t)=\prod_{j=1}^J\rho_j(t)$. Then
$$
           I(D_*;Y_{\rm slice})
              \le C_\sigma\sum_i E P_i(T_i)^2 .                 \tag{7}
$$
To check this, let $f_q$ be the noise density at mean $q$,
$m_t(y)=E_t f_{Q_i}(y)$. The centered input at each $y$ is
$f_{Q_i}(y)-m_t(y)$. Conditional expectation to the far target
has norm at most $P_i(t)$ times its norm, by successive screening.
Divide the squared norm by $m_t(y)$ and integrate to obtain the
conditional chi-square bound. The input integral is uniformly
bounded by
$\int(\sup_{|q|\le1} f_q(y))^2/\inf_{|q|\le1}f_q(y)\,dy<\infty$
since the tails are Gaussian times at most a linear exponential.
Use KL bounded by chi-square and the history chain rule. This
proof charges the **actual** noisy readings, with no auxiliary
flags to reveal.

For example, outside history events of probability $o(N^{-3})$
per step, a product bound $P_i\le C N^{-s}$ for $s>3/2$ suffices.
It is the sum in (7) that matters. No independence of shells is
required. The test can be weakened by taking successive output
to input norm ratios just for the propagated likelihood at each
$y$ and integrating their squared product against the above
input variance measure. Zero outputs stay zero.

**A real obstruction to using (1) alone.** With probability
$\varepsilon$ copy a shared flag of value one onto both sides,
otherwise use zero on both sides. The mutual information is
binary entropy tending to zero but the centered normalized flag
has correlation one. Even adding independent flips of probability
$\varepsilon^2$ leaves correlation tending to one. Thus (1)
or small relative entropy to a comparison law does not justify
the maximal correlation premise of (7).

## 5. A full test on a massless model

On the four-torus of side $N$ take $F$ standard Gaussian on
the space of exact real lattice curls in three independent
colors. Observe $Y_i=q_i(F)+\sigma Z_i$ with independent standard
normals and fixed $\sigma>0$. Use a fixed finite list of
bounded-support smooth singlet functions at every site on one
spatial slice, with bounded overlap and
$$
 |q_i|\le1,\qquad
 \|\nabla q_i\|\le C/\sqrt\beta,\qquad
 \|\nabla^2 q_i\|_{\rm op}\le C/\beta,\qquad
 \beta\asymp\log N .                                           \tag{8}
$$
For instance take the scalar parts of $\exp(F_p/\sqrt\beta)$
and of $\exp(F_p/\sqrt\beta)\exp(-F_q/\sqrt\beta)$ on adjacent
faces, using imaginary quaternions. The derivative bounds follow
from the integral derivative formula for a unitary exponential.
These are probes of a **linear** curl. They are not the exact
holonomies of Wilson links. The model has the massless free
propagator.

For the entire field $D_*$ outside a fixed physical collar,
$$
                 I(D_*;Y_{\rm slice})=O_\epsilon(N^{-5+\epsilon})
                 \quad\text{for every }\epsilon>0 .            \tag{9}
$$
All readings can share faces and have neighbors already observed.
To prove it, first establish a dimension-independent perturbation
estimate.

### Two projections in a nearly Gaussian singlet law

Use a Euclidean space of three-color vectors with common $SO(3)$
action and no fixed vector. Take a smooth invariant density
proportional to $\exp(-|z|^2/2-W(z))$ with
$\|\nabla^2 W\|_{\rm op}\le\delta\le1/4$ everywhere.
Let $X,Y$ be orthonormal coordinate projections onto invariant
subspaces with Euclidean cross norm $u\le1/2$ (the norm of the
product of orthogonal projectors). Then for every centered
invariant $f(X)$,
$$
             \|E[f(X)\mid Y]\|_2\le C(u^2+\delta)\|f\|_2 .     \tag{10}
$$
The quadratic power is useful. A direct first derivative estimate
would charge one power of $u$.

Complete $X,Y$ by orthonormal coordinates on the orthogonal
complement of their combined span. Group $X$ and the added
coordinates into $x$, and write $y=Y$. These are invertible
linear coordinates. The Gram matrix of their rows has identity
diagonal blocks and cross norm $u$. Its inverse $G$ has spectrum
in $[2/3,2]$ and cross block of norm at most $u/(1-u^2)$.
The potential in these coordinates is
$V=(x,y)^T G(x,y)/2+w$, with $\|w''\|\le2\delta$ and
$V''\ge(1-\delta)G\ge I/2$. The whole law, each conditional
law in $x$ and the $y$ marginal therefore have Poincaré constant
at most two by the strongly convex Poincaré inequality (for the
marginal simply use tests of $y$). Set $h=\|G_{yx}\|+2\delta$,
$m=E[x\mid y]$, $s=\nabla_y V$, $g=E[f\mid y]$ and
$v=E[(f-g)(x-m)\mid y]$. Conditional differentiation yields
$$
 \nabla g=-G_{yx}v-\operatorname{Cov}(f,\nabla_y w\mid y),\qquad
 Dv=-E[(f-g)(x-m)(s-E[s\mid y])^T\mid y].
$$
The second covariance in the first formula has norm at most
$C\delta\sqrt{\operatorname{Var}(f\mid y)}$ by testing unit
directions and applying conditional Poincaré.

**The dimension check.** Pair $Dv$ with a matrix $U$ of unit
Hilbert–Schmidt norm. In the conditional $x$ law the variance
of $(x-m)^T U(s-E[s\mid y])$ is at most $C h^2$.
Indeed its gradient is the sum of $U(s-E[s\mid y])$ and
$(D_x s)^T U^T(x-m)$. The two expected squared norms are
at most $2h^2$ each, since $\|D_x s\|\le h$ and the covariance
operators of $s,x$ have norms at most $2h^2,2$ by Poincaré.
Apply Poincaré once more. Duality and Cauchy–Schwarz now give
$\|Dv\|_{\rm HS}^2\le C h^2\operatorname{Var}(f\mid y)$.

The vector $v$ has $Ev=0$ by color invariance. It transforms equivariantly
and the $x$ space has no fixed direction. Apply marginal Poincaré
componentwise to $v$ and then to $g$. This gives
$\|v\|_2\le Ch\|f\|_2$ and
$\|g\|_2\le C(uh+\delta)\|f\|_2$, proving (10).
One may start with smooth bounded invariant tests and use density
by smoothing and color averaging. The estimate has no dimension
factor from the intermediate vector.

### Apply the estimate under the actual observation history

With probability at least $1-O(N^{-12})$ all observations have
absolute value at most $C_\sigma\sqrt{\log N}$ by a union bound.
Use for each step only the event on its own previous answers.
For each such history the posterior perturbation is
$$
              W(F)=\sum_{l<i}(y_l-q_l(F))^2/(2\sigma^2).
$$
By bounded overlap, (8) implies
$\|W''\|_{\rm op}\le C_\sigma(1+\sqrt{\log N})/\beta=o(1)$
on the entire exact-curl space. Indeed its quadratic form on
a unit vector is bounded by this number times the sum of squared
local restrictions, which is bounded. A bound on the *value*
of $W$ would instead cost a volume factor.

Thick shells still screen. In the unobserved law fix tangential
boundary curls of a cubical box. The conditional Gaussian
fluctuations are the kernel of this restriction. A potential
with zero tangential boundary curl restricts to a gradient on
the cubical three-sphere. Extend and subtract that gradient.
Split the potential with zero tangential boundary values into
the two sides. Their curls are orthogonal with disjoint face
supports, proving conditional independence. Enlarging the fixed
surface to a band by conditioning on more coordinates on each
side preserves this splitting. Choose the band wider than any
measurement so the posterior factors preserve it too.

The row spans of two consecutive shells of raw curls are
the projections of their coordinate faces onto the exact-curl
space. They are invariant color subspaces. Their Euclidean
cross norm is at most $C L^{-2}$ by (2) or tensor.md (1)
with the inner shell enclosed in a cube. The local harmonic
and whitening arguments apply unchanged on the torus since
the cubes and their extension collars fit in a nonwrapping
chart. Constants are independent of the scale and large $L$.
Equation (10) gives $\rho_j(t)\le C(L^{-4}+\delta)$ for every
step on good histories. First fix $L$ large enough, then take
$N$ large enough, to obtain $\rho_j\le L^{-4+\eta}$ for any
fixed small $\eta>0$. With $J=\log_L N+O(1)$, (7) now gives
$O(N^3 N^{-8+2\eta}+N^3N^{-12})$. This proves (9).

**Interpretation.** This comparison answers the adjacency
question for one genuinely correlated massless law. It also
shows why losing the signal at fixed noise cannot itself
certify a mass gap. In Wilson variables the prior is not a
small global Hessian perturbation of the Gaussian curl law.
The next test is contraction for the actual shell likelihoods,
with the earlier local factors present, across the missing
range of radii.

## 6. Reproducible stress tests

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_blocks.py`.
These checks use linear algebra and quadrature, with no Wilson
sampling. For parallel 01 faces in the central $k$-cube of a
free $l$-cube, the script computes their covariance $C$ and the
covariance $C_0$ remaining at fixed outer boundary. The squared
singular values $s_j$ are the generalized eigenvalues of
$(C-C_0,C)$. The cosine-transform implementation is compared
against direct curl matrices and the independent sums of
[check_tensor.py](check_tensor.py).

For these inner Gaussian variables modulo a common color rotation,
the exact chi-square dependence with the full boundary is
$$
 \int_0^\pi\prod_j
 \frac{1}{(1-s_j)(1-2s_j\cos\theta+s_j^2)}
 \frac{1-\cos\theta}{\pi}\,d\theta-1 .
$$
Indeed the invariant projector is the Haar average of rotations.
Trace the symmetric powers of $K^* K$ tensored with a rotation,
and sum the resulting geometric series over mode occupations.
The three rotation eigenvalues are $1,e^{i\theta},e^{-i\theta}$.
The class measure follows from the unit quaternion sphere under
the double cover. In one mode the integral minus one is
$s_1^2/(1-s_1^2)$, checked separately. The script uses quadrature
and removes the linear term whose integral vanishes.

| Outer side | Inner side | Faces | One-color sum of squared singular values | Singlet chi-square |
|---:|---:|---:|---:|---:|
| 12 | 3 | 36 | 0.007132 | 0.00004194 |
| 16 | 4 | 144 | 0.008216 | 0.00005544 |
| 20 | 5 | 400 | 0.009884 | 0.00007915 |
| 24 | 6 | 900 | 0.010521 | 0.00008946 |

These are illustrative finite ratios, outside any claimed numerical
threshold for $c_0$. They probe one orientation only. At fixed $k=2$,
increasing $l$ from 16 to 32 reduces the singlet chi-square from
$2.47\cdot10^{-8}$ to $7.86\cdot10^{-11}$.

Further tests check the shell product in a Gaussian chain with
overlapping quadratic likelihood factors and the rare flag in §4.
The script also tests why the additive $\delta$ in (10) matters.
For independent standard three-vectors $X,Y$ multiply their density by
$1+\epsilon h(X)h(Y)$, $h(X)=e^{-|X|^2/4}-E e^{-|X|^2/4}$.
The log perturbation has bounded second derivatives of order
$\epsilon$, but the two radial tests have correlation
$\epsilon\operatorname{Var}(h)$ even for perpendicular subspaces.
Thus estimating the perturbation by the unperturbed angle alone
would fail.
