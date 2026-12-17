# How much of a Wilson slice do relative orientations reveal?

[Map](proof-map.md) · [Noise test](noise-loops.md) · [One and two paths](rotations.md) ·
[Fixed pin](fixed-pin.md) · [Checks](check_relative.py)

**Finding.** In three spatial dimensions the exact local relative
data can already encode essentially the entire SU(2) slice. There
is no need to transmit a distinguished color frame across the
slice. Short loops can determine consistent frames all along it.

* 🟢 On a finite cubic spatial torus, elementary square traces
  and traces around two squares sharing an edge determine the
  gauge orbit almost surely up to three winding signs. The
  longest measured loop has six links. All locations are used.
* 🟢 The extra predictive information in the signs at two cuts
  admits a finite-volume entropy bound averaged over the
  position of the remote cut. It needs neither a spectral gap
  nor a hypothesis about the free energy of a twist.
* 🟡 With the reconstruction and approximation hypotheses in §4,
  unrestricted functions of these local readings on two slices
  retain the full fixed-pin **exponential rate**. The pin is
  sampled once for the trajectory and kept fixed. At logarithmic
  running, sufficiently fine polynomial precision suffices.
* 🔴 A common positive rate and the full Yang–Mills problem
  remain open. In particular the length of a loop and the
  degree of a function of many loop traces are different.

## 1. A length-six generating set up to the center

Use the spatial Wilson links on one slice of a periodic cubic
lattice with all side lengths at least five. Use
$s(U)=\operatorname{tr}(U)/2$ and label the elementary squares
by position and plane. Record the array $Q$ of

1. $s(P)$ for each elementary square,
2. $s(PP'^{-1})$ for each pair of distinct elementary squares
   incident to a common edge, based at the same end of that
   edge and both traversing it first in the same direction.

In the second trace cyclic cancellation leaves six links. Include
both coplanar and bent pairs. The measurements are ordinary
contractible Wilson loops with **exact** real values. The
statement holds for any law absolutely continuous relative to
product Haar, in particular any finite Wilson marginal at finite
coupling.

**Link to the transport test.** For each positive spatial link
$e=(x,y)$ take the five routes from $x$ to $y$ consisting of
the direct link and its four spatial square detours. Denote
their transports by $V_0,\ldots,V_4$. The Gram matrix in four
real quaternion coordinates has entries $s(V_i^{-1}V_j)$.
Its first row gives the square traces. The other off-diagonal
entries give exactly the six-link traces above, since a based
square is $V_0 V_i^{-1}$. These matrices depend only on the
relative labels $V_0^{-1}V_i$. The proof uses overlapping
bundles **in all three directions**, not one disjoint family
of sections. No choice of a common external frame is observed.

### Reconstruct a frame at one site

At a vertex there are six signed coordinate rays. The twelve
squares at the vertex correspond to unordered pairs of rays on
different axes. Orient each square once at that base. Write
its quaternion as $(p_0,v_p)$ with $v_p\in\mathbb R^3$.
Its length is known, and for any two faces sharing a ray we
know their dot product from
$$
           s(PP'^{-1})=p_0p'_0+v_p\cdot v_{p'} .
$$
Changing a traversal to start along the shared ray just
changes the sign of the corresponding imaginary vector as
needed. In particular the four vectors at each ray have a
known Gram matrix. They are almost surely in generic position.
Under product Haar, condition on the six spokes. Each square
has its own two outer links, disjoint from the outer links
of all the other squares at this vertex. The twelve imaginary
vectors therefore have a joint density. Generic statements
transfer to the Wilson law by absolute continuity.

The overlapping Gram matrices determine all twelve vectors
up to **one** orthogonal map. Here is the missing rigidity
argument.

* The three faces on two positive rays form a basis with
  known Gram matrix. Align it in the two reconstructions.
* At each positive ray two basis faces have been fixed. Its
  two mixed-sign faces have fixed projections on that plane
  and known lengths and mutual dot product. They are determined
  up to simultaneously reflecting both in the plane. There
  are at most three binary choices in total.
* At each negative ray the two mixed faces already considered
  come from different positive rays. Their dot product must
  be preserved. Given the basis, two different proposed maps
  $R_i,R_j$ would require $u^T(R_i^T R_j-I)v=0$ for two
  generically positioned vectors. This is a null event. The
  three positive-ray planes are distinct. Thus the three maps
  must all be the identity. There are only finitely many cases.
* Each remaining negative-negative face has dot products with
  four determined mixed faces on its two rays. Three span
  almost surely, determining that vector.

This argument uses the overlap of the stars. The failure of
pair traces on the [three-loop graph](cut.md#2-a-non-abelian-test-on-the-cubic-lattice)
is compatible with it.

### Join the frames and check their handedness

Compare two configurations with the same data. Denote their
link rotations by $A_{xy}=\operatorname{Ad}(U_{xy})$ and
$A'_{xy}$. At each vertex we just obtained $R_x\in O(3)$
carrying all twelve based vectors to the primed ones. Transport
of a face to the next basepoint along an edge is conjugation.
Three independent shared faces therefore give
$$
                  A'_{xy}=R_x A_{xy} R_y^{-1}.                 \tag{1}
$$
In particular the determinants of the $R_x$ are constant.
Go around a square. If $R_x$ were improper, conjugating its
rotation by $R_x$ would give the adjoint rotation of
$(p_0,-R_x v_p)$, because the cross product changes handedness.
But the reconstructed quaternion is $(p_0,R_x v_p)$. These
two have the same adjoint only when $p_0=0$ or $v_p=0$. This
is excluded almost surely. Thus all frames are proper. The
orientation information comes from closing a loop, with no
triple-trace input.

Lift each $R_x$ to an SU(2) gauge transformation. After gauge
alignment the links differ by signs $\eta_e$. Square traces
are nonzero almost surely, hence $\prod_{e\in p}\eta_e=1$
on each square. On a three-torus the remaining classes modulo
vertex signs are
$$
             H^1(\mathbb T^3;\mathbb Z_2)
                    \simeq (\mathbb Z_2)^3=:G .
$$
Indeed cut along the three coordinate seams, integrate the
flat signs on the box, and restore the three periods. Each
class preserves the readings. The eight orbits are distinct
generically, as a nontrivial twist changes the sign of a
nonzero trace around some winding cycle. Three such winding
trace signs complete the label. All choices of frames and lifts
can be made measurably, for example by finite branching and
lexicographic choices in the constructions above.

**Sharp length for contractible traces.** Below length six only elementary
squares and constants occur for contractible walks. On a torus
of $V$ sites these give $3V$ real numbers, versus dimension
$3(3V)-3V=6V$ of the generic orbit space (the gauge stabilizer
is discrete). On a maximal-rank patch the analytic map has
positive-dimensional fibers by the constant rank theorem.
Product Haar has smooth positive density in local orbit
coordinates there, so even deleting a null set cannot give
injectivity modulo a finite ambiguity. This is a length
threshold, with no minimality claim for the number of loops.

## 2. Which signs can pass between two cuts?

Take even time circumference $T$ in lattice units. The full
spatial orbit on a slice is $X=(Q,g)$ with $g\in G$ after a
choice of section. A twist is multiplication by a fixed flat
spatial center cocycle on **every** time slice. The temporal
links stay unchanged. This preserves the Wilson action, the
slice reference law and local contractible observables. The
slice reference disintegrates with uniform $g$. The symmetric
transfer kernel has the form
$$
                K((q,g),(q',g'))=k(q,q',g^{-1}g').
$$
Integrate out temporal links to use this version. The formulas
also allow marked path data inside a time step by using their
conditional law given the adjacent orbits. For gauge-invariant
data this follows by choosing representatives and integrating
the temporal links independently in distinct intervals.
A simultaneous-twist-invariant mark depends on the lifts only
via relative signs. Local gauge-invariant functions supported
in a contractible box qualify, since a flat twist is a gauge
transformation there.

Given $Q_0,Q_n$, the conditional predictions of an invariant
word from $X_0,X_n$ can only depend additionally on the
relative sign $r=g_0^{-1}g_n$. Its distribution need not be
uniform. For invariant observables in opposite open arcs the
conditional covariance matrix given $Q_0,Q_n$ factors through
the centered functions of $r$, by screening on the full cuts.
Thus it has rank at most seven **at each pair of readings**.
This does not bound the rank of the averaged matrix.

## 3. Spending the three bits once

Let $A$ be bounded by $M$ and invariant under gauge and
simultaneous twists. It lives in the first $k$ steps of the
arc from slice 0 to slice $n$, $k\le n<T$. Time may be read
backwards. Write $E$ for true periodic expectation. For any
interval $I$ of $m$ successive eligible arc lengths,
$$
 \boxed{\displaystyle
 \frac1m\sum_{n\in I}
 \|E[A\mid X_0,X_n]-E[A\mid Q_0,Q_n]\|_2^2
           \le 2M^2 |G|\log |G|\,\frac{k}{m}.}                \tag{2}
$$
The inequality also works with a different such observable for
each $n$ within the same bounds. Logarithms use nats.

**Reference ensemble.** On a closed loop of $Q$'s use kernel
$\bar k(q,q')=|G|^{-1}\sum_d k(q,q',d)$. Conditional on that
loop, independently choose the increment $d_i$ of each step
proportional to $k(q_i,q_{i+1},d_i)$, with the same internal
mark kernels. Use a uniform starting lift. In this reference
law, denoted by a star, the product of increments is unconstrained.
Conditioning on total product 1 recovers the periodic law.
Its probability is
$$
  \Pr_*(\text{closure})=
     \frac{\operatorname{Tr}K^T}
          {|G|\operatorname{Tr}(K_{\rm inv}^T)}
     \ge |G|^{-1}.
$$
Here $K_{\rm inv}$ is the restriction to twist-invariant
functions, identified with $\bar k$. The factor $|G|$ counts
the starting lift. The inequality follows by orthogonal sector
decomposition and even $T$ for the self-adjoint kernel. On a
finite lattice bounded kernels have finite Hilbert–Schmidt
norm, so the powers used here are trace class. The reference is solely a tool for bounding an
error on the original periodic ensemble.

**Entropy identity.** Let $r_n=d_0\cdots d_{n-1}$ and set
$H_n=H_*(r_n\mid Q_0,Q_n)$. Use as prefix data $B_k$ the
first $k$ steps of the quotient path, their increments, and
all needed invariant marks. Inside the reference loop,
conditioning on the endpoints separates the two arcs. After
revealing $B_k$, the remaining product from $Q_k$ to $Q_n$
has the reference bridge law between those endpoints. The
known prefix just permutes the product labels. Stationarity
therefore gives exactly
$$
 I_*(r_n;B_k\mid Q_0,Q_n)=H_n-H_{n-k}.                         \tag{3}
$$
In particular $0\le H_n\le\log |G|$, $H_0=0$, and the
sequence is nondecreasing. This is where the intermediate
label must be kept shared.

**Return to the actual law.** Given the endpoints and $r_n$,
closure restricts only the complementary arc. Thus the full
periodic predictor is $E_*[A\mid Q_0,Q_n,r_n]$. Approximate
it by $E_*[A\mid Q_0,Q_n]$. The actual quotient predictor
does at least as well in periodic squared norm. Changing the
cost of this trial estimate to the reference costs at most
$|G|$ by the closure probability. Conditional Pinsker bounds
the reference cost by $2M^2(H_n-H_{n-k})$. Summation over
$I$ cancels all but at most $k$ positive entropy terms, proving
(2). No independence between different choices of pin was
used. There is no pointwise assertion for the exact antipode.

## 4. The gap test can use only the short-loop arrays

Take the hypotheses and order of limits of
[fixed-pin.md §§1–3](fixed-pin.md#1-setup-and-hypotheses).
Require the bounded approximations $B_j$ to be gauge and
simultaneous-twist invariant, with supports in fixed physical
slabs for each $j$. This is automatic for local Wilson cylinders
in contractible boxes. If $F$ itself is invariant, one may
also average an approximant over the symmetry group by
reflection-norm contraction, provided the resulting observable
is still supported in the required time slab. We do not verify
the external construction or the approximation claim here.

Use physical circumference $2L$ with $T=2L/a$ even. Choose
$h$ uniformly from mesh points in $[0,L/2]$, independently of
the lattice, and put the pin at time $p=L-h$. Hold this
choice fixed throughout the trajectory. At fixed $t\ge0$ and
large $L$ the negative-time word lies in the backward arc
from $t$ to $p$, of length $L+t+h$. A bounded reflected
witness $B'_j=\tau_t\theta B_j$ lies in the forward arc.
Let
$$
 \begin{aligned}
 g&=E[F\mid X_t,X_p], &\bar g&=E[F\mid Q_t,Q_p],\\
 w&=E[B'_j\mid X_t,X_p],&\bar w&=E[B'_j\mid Q_t,Q_p],\\
 W_Q(t)&=\overline{\lim}\ E_h E|\bar g-E[F\mid Q_p]|^2 .
 \end{aligned}
$$
Expectations in each row are taken at the known choice of pin.
The upper limits are cutoff first, then volume along the
specified subsequence. Use the same fixed admissible time
grid of stride $b$ as for the original filtered word, with
positive-energy vector $v$ and bottom energy $m_v$.

**Conditional spectral identity.**
$$
              \boxed{\limsup_{n\to\infty}
                  W_Q(nb)^{1/(2n)}=e^{-b m_v}.}              \tag{4}
$$
Thus this rate on a total filtered family tests the same
spectral edge as full orbit predictions. No common bound
on the degree or regularity of the function of $Q$ is imposed.

**Upper bound.** The antipodal slices $t,t-L$ separate the
word from $p$ (at coincident cuts use the same slice). The
projection onto their complete orbits has squared norm given
by reflection. Thus
$$
  \overline{\lim}\sup_h \|g\|_2^2\le C(2t),\qquad W_Q(t)\le C(2t).
$$
Likewise the antipodes $D,D-L$ screen the pin at every fixed
$D>0$ and sufficiently large $L$. The pin prediction alone
therefore vanishes in norm uniformly in $h$ after the two
limits, by $C(2D)\to0$. This uses only the time filter.

**Opposite probe.** Apply (2) to $B'_j$ along the forward arc
of length $L-h-t$. It is a prefix of at most $k_j=O_j(1/a)$
steps for fixed $j$, and $m\asymp L/a$. In particular
$$
       E_h\|w-\bar w\|_2^2\le C_j/L .
$$
Full-cut screening and orthogonal projection give the exact
decomposition
$$
   E[F B'_j]=E[\bar g\bar w]+ E[(g-\bar g)(w-\bar w)] .
$$
Average in $h$. The second term vanishes in the two limits by
the uniform full-predictor bound, even when $E|F|^2$ diverges.
The first is bounded in upper limit by $M_j\sqrt{W_Q(t)}$,
since the pin-only part disappears. This is precisely the
mixed moment estimate needed in [fixed-pin.md §3](fixed-pin.md#3-exact-rate-including-signed-cross-correlations).
For clarity, a simultaneous Gram limit gives a positive
contraction $T_b$ and vectors $f,b_j$ with
$\|f-b_j\|\le\epsilon_j\to0$. The signed spectral moments
$\langle f,T_b^n b_j\rangle$ have root limsup at most
$r=\limsup W_Q(nb)^{1/(2n)}$. The Cauchy-transform argument
there places each signed measure in $[0,r]$. Taking $j\to\infty$
puts the diagonal measure of $f$ there too. Its upper support
edge is $e^{-b m_v}$, proving (4) with the upper bound.
The bounds $M_j$ may grow. No exchange of approximation
and long-time limits is needed.

**Predictor localization.** There is also a statement about
the actual predicted variable. Use (2) on the backward arc
for $B_j$ instead. Its prefix length is $O_{j,t}(1/a)$ at
each fixed $t$. The projection difference for $F-B_j$ is
bounded by its full two-cut projection norm, in turn at most
its reflected norm at zero. Indeed $X_0,X_{-L}$ screen the
negative slab from both cuts $t,p$. Thus
$$
              \overline{\lim}\ E_h\|g-\bar g\|_2^2=0           \tag{5}
$$
by taking $j\to\infty$ last. The same proof works uniformly
in the individual estimates on a fixed physical horizon, with
the expectation over $h$ inside the time supremum. It is not
a bound on the expected maximum over all microscopic steps.
It does not give an $o(a)$ error per step. The compressed
predictions need not be nested at finite mesh.

## 5. A finite precision version

Under the additional scaling $\beta=O(\log(1/a))$ at fixed
physical period, (4) and (5) also hold with every trace
rounded to mesh $a^K$ for **one sufficiently large fixed**
$K$. Thus $O(\log(1/a))$ bits per scalar suffice. There are
still $O_L(a^{-3})$ scalars per slice. The proof gives no
practical value of $K$ and no fixed-precision conclusion.

### Good local geometry

Here are details of the stability argument. At each vertex
use a finite polynomial nondegeneracy test $J$ on its link
neighborhood. Take the product of squared factors, with
fixed rescaling to lie in $[0,1]$. Include

* determinants of all triples of the twelve based imaginary
  vectors and scalar parts of all twelve squares,
* the nonzero mixed-pair discrepancies used to exclude
  improper choices at the positive rays in §1. For each
  negative ray and pair of distinct proposed maps on its
  two incident mixed faces, include the numerator of
  $u^T(R_i^T R_j-I)v$ after clearing the plane reflection
  denominators. Here the choices are identity and the two
  appropriate plane reflections, excluding the case that
  both maps are identity.

All necessary projection denominators are nonzero on the
triple test. The generic-position proof gives $J>0$ almost
surely under Haar. There are constants $c,C>0$ with
$\Pr_{\rm Haar}(J<\eta)\le C\eta^c$. For example cover the
finite product of three-spheres by bounded stereographic
charts of bounded density with denominators bounded above
and below. On each chart clear denominators to get a
nonzero real polynomial. Its sublevel volume on a bounded
box has a power bound. Rotate to a line direction in which
its top homogeneous part is nonzero, so the leading
coefficient in that variable is constant. A degree-$m$
univariate polynomial with that coefficient can be small
only near one of its $m$ complex roots, within $O(\eta^{1/m})$.
Integrate the other directions. Nonzero constants are immediate.

Under the Wilson law the joint density of a fixed number $r$
of links relative to product Haar is at most
$C_r(1+\beta)^{3r}$. This follows by restricting the conditional
normalizing integral to a ball of radius $c/(1+\beta)$ per link
around a maximizer, as in [patch.md §2](patch.md#2-boundary-information-and-the-open-box).
Take $\eta=a^A$ for a sufficiently large fixed $A$. A union
bound shows that all $J$ on the two slices exceed $\eta$
with probability tending to one at fixed period, uniformly
in the cut positions.

### A local inverse estimate without propagating frame errors

Choose an oriented orthonormal frame $S_x$ by Gram–Schmidt
on the first two positive basis vectors and their cross
product. For two good configurations compare the adjoint
links in these canonical frames,
$S_x^{-1}A_{xy}S_y$ and its primed counterpart. The following
argument supplies a uniform polynomial modulus without
estimating the condition number of a long product.

For each link use a fixed neighborhood containing the endpoint
stars, the stars at every corner of a plaquette through that
edge, and the traces for those stars. Equality of these traces
implies equality of the two canonical adjoint links by the
local proof of (1), including the handedness check around
that plaquette. On the compact domain where all involved
$J\ge\eta$ in both configurations, require the canonical
links to differ in Frobenius norm by at least $a^B$, with
$B>A+5$ fixed. Take $A,B$ integral. The minimum possible
maximum discrepancy of the traces, capped at one and defined
as one for an empty domain, is strictly positive. As a
function of $a$ it is semialgebraic by real quantifier
elimination (the Tarski–Seidenberg theorem). Indeed all
variables range in a fixed product of real algebraic spheres,
and the frame construction uses rational operations and
positive square roots.

For clarity, a positive bounded semialgebraic function on an
interval next to zero is bounded below by a power there. Its
graph has empty interior so it lies in a finite union of zero
sets of nonzero polynomials, by a polynomial sign description.
Multiply them and remove any power of the value variable.
The remaining constant coefficient in that variable is a
nonzero polynomial in $a$, of magnitude at least $c a^m$
for small positive $a$. All the other terms together have
magnitude at most a constant times the function value. This
proves the asserted lower bound. There are finitely many
geometries. Choose $K$ larger than all the resulting powers.

Consequently, in the same rounding cell any two good slices
agree on every canonical adjoint link to $a^B$. After lifting
the frames, their fundamental links agree to $O(a^B)$ up
to edge signs, since the adjoint covering has a uniformly
Lipschitz local inverse modulo signs. The signs are flat:
a negative square product would change a trace by at least
$2|s(P)|-O(a^B)$, whereas goodness gives $|s(P)|\ge c a^A$
and the measured traces agree to $O(a^K)$. Increase $K$
above $B$ as well. We can thus match the eight lifts of
one orbit label to those of the other, up to vertex gauge,
with link error $O(a^B)$. This is done independently at the
two cuts.

### Stability of bounded predictions

For a bounded gauge-invariant target supported strictly off
the two slices, its predictor given the exact quotient labels
is the ratio of two integrals. Sum over all eight lifts at
each endpoint using equal reference weights, integrating the
remaining links with the actual Wilson weight in numerator
and denominator. Gauge choices of the representatives do not
matter. This follows by disintegration of the product Haar
reference, whose lift distribution is uniform. The posterior
weights after integration need not be uniform.

Match the lifts for two good data sets as above, gauging the
fixed endpoints before integrating. Only $O_L(a^{-3})$
plaquettes touch the changed links. Hence the log weights
differ pointwise by $O_L(\beta a^{B-3})=o(1)$. The target
integrand is unchanged. The two ratios differ by $o_L(1)$
times the target bound, uniformly over good configurations
in a rounding cell. Choose any good representative per
nonempty good cell, using zero otherwise. On bad inputs
the error is at most twice the bound. Projection minimizes
mean-square error, proving that rounding costs $o_L(1)$
in second norm for each bounded probe. The same argument
works with a single cut. At any fixed time the probe used
in the backward comparison and its reflected counterpart
have positive collars. Combining with §4 proves the finite
precision claim by first taking the physical limits and only
then improving the bounded approximation. For the pin-only
prediction of $F$ one can directly use its vanishing full
norm in the two limits.

## 6. What the reduction says about the remaining problem

For the selected tests, the averaged remote-pin experiment can
retain the energy edge using exact local scalars at all sites.
The nonlocal winding choices alone cannot account for a slow
mode inaccessible to those arrays. This conclusion uses time
averaging of the **pin position**, not independent resampling
during propagation, and it concerns the indicated order of
limits. It does not say that individual plaquettes detect
every state, or that three bits can be discarded in a generic
classification problem.

An arbitrary function of the array can multiply readings at
all sites and invert nearly singular Gram matrices. The same
facts which make length six sufficient also make pointwise
coordinate stability delicate near small curvature. Bounds
on fixed total degree in [walls.md](walls.md) and [tensor.md](tensor.md)
do not control this whole class. The [gapless control](joint.md)
exemplifies the order-of-limits risk. A useful next distinction
is whether the signal survives **a fixed amount of noise on the local
traces** as the mesh shrinks. Section 5 tolerates only a
shrinking rounding scale.

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_relative.py`
for the geometry, twist and finite transfer checks. The seeded
$5^3$ product-Haar test reconstructs the adjoint links in
local frames to within $3\times10^{-12}$, rejects all wrong
local reflection branches and checks all eight twists. With
traces rounded to multiples of $2^{-44}$ on that same sample,
the maximum error diagnostic was below $5\times10^{-10}$.
This is a finite stress test, with no suggested uniform bit
count. The separate 16-state transfer example has two quotient labels
and eight lifts. Its conditional covariance achieves rank
seven, and (3) agrees with direct summation to within
$10^{-14}$. It is an algebra check, not a Wilson simulation.
Neither test verifies the continuum assumptions.
