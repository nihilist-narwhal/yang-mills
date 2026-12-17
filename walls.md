# Seven stress tests for the persistent prediction

[Map](proof-map.md) · [Previous window test](window.md) ·
[Two gapless controls](controls-gapless.md) · [Numerical checks](check_walls.py)

The question is whether a long-lived physical signal can pass
the local randomness tests. The result depends on what information
the decoder can combine. Here is the present dependency map.

| Test | Result | Limit of the inference |
|---|---|---|
| 1. Integral of the noisy-link response | 🟢 At the strong endpoint the residual is comparable to a bounded function of the stochastic generator, up to a negligible error. | This locates the same slow modes in two formulations. It supplies no positive lower edge. |
| 2. Locality, gauge symmetry, weak hiding, strong decoding | 🟢 A local SU(2) link model with a Gaussian scalar sector passes these diagnostics with a closing edge. | Its magnetic action differs from fundamental Wilson. |
| 3. Sum local readings over the entire window | 🟡 Under the stated source estimates a Wilson prediction has vanishing projection on this whole class, including pin-dependent coefficients. | Fixed lattice range and fixed polynomial degree. The estimate detects a difference from control 2. |
| 4. Hide the sign of the scalar | 🟢 A gapless Gaussian singlet survives invisibility to all fixed-range additive observables without side information. | This control has a flat discrete connection. It tests the inference from additive invisibility, not the complete Wilson hypotheses. |
| 5. Send the signal on thin strings | 🟢 Exact Wilson conditional randomness suppresses separated multilinear paths. | This estimate alone needs separated links. |
| 6. Sum paths through a tube | 🟢 Arbitrary overlap is allowed with controlled crossing width and degree. | The estimate weakens with the width and degree. |
| 7. Products of separated plaquettes | 🟡 Fixed order with arbitrary overlap between terms, under interior source estimates. | Intermediate separations and growing order are open. |
| Collective decoding in the actual theory | 🔴 Open | Need a uniform bound surviving nonlocal, nonlinear tests on growing supports. |

## 1. Audit of the window argument

In [window.md](window.md) the $m^{-2}$ estimate is for the
average of smoothed regressions $H$. The difference between
$H$ and the original prediction costs order $\sqrt D$ in
norm. Substituting the original prediction into the endpoint
bound would lose the squared-mesh conclusion. Reusing one
measurement noise across time would also invalidate the sum.

In [patch.md](patch.md) the whitened curl comparison is
necessary. Even in a Gaussian box the patches can be correlated.
The entropy argument controls a sum of informations between
individual patches and the exterior. It cannot be used to
bound the information between their union and the exterior
without buffer separation. The normalized prediction application
takes the bounded-witness limit after the physical limits.

### An exact comparison at the strong endpoint

In one finite volume condition on the raw spatial pin. Use
the full Wilson probability space with the pin averaged at
the end. Write $L$ for the **nonnegative** generator of
reversible diffusion on all unpinned links, with quadratic
form $E|\nabla u|^2$ in the round product metric. It acts
separately at each fixed pin. This is stochastic time. The
physical transfer Hamiltonian is a different operator.

For any real square-integrable target $F$ of the field, let
$R_F(t)$ be its expected posterior variance for the raw channel
$Z=tU+\sqrt t\,N$, with the pin known. Put
$$
        S_F(t)=\langle F,L(L+t)^{-1}F\rangle,\qquad t>0 .
$$
Then
$$
 S_F(t)\le R_F(t),\qquad
 R_F(T)\le C S_F(T)+o(a^2)\|F\|^2,\quad T=C_*\beta.          \tag{1}
$$
The first bound holds at every precision. The second uses
the high-field estimates and order of limits of
[window.md §4](window.md#4-a-direct-experiment-on-the-original-su2-links).

**Lower bound.** For a smooth test $u$ the posterior generator
applied to $u$ is
$$
          J=Lu-\nabla u\cdot(Z-tU).
$$
Indeed the field likelihood is proportional to $\exp(Z\cdot U)$
in the unit-link embedding, and the subtracted vector $tU$ is
normal to the tangent space link by link. Integration by parts
gives $E[J\mid P_{\rm raw},Z]=0$. Conditioning on the field
instead gives $E[J\mid U,P_{\rm raw}]=Lu$ and
$\|J\|^2=\|Lu\|^2+t\langle u,Lu\rangle$. Thus
$$
 |\langle F,Lu\rangle|^2\le R_F(t)
             \big(\|Lu\|^2+t\langle u,Lu\rangle\big).
$$
Take $u=(L+t)^{-1}F$ and use the spectral theorem. Resolvent
approximation by smooth tests follows from ellipticity on the
compact product for each fixed pin, or apply the inequality
to smooth $F$ first and use $L^2$ continuity in each fiber.

**Upper bound.** For every $u$ the high-field proof gives
$R_u(T)\le C E|\nabla u|^2/T+o(a^2)\|u\|^2$ with a relative
error uniform over inputs. Use the estimator for $u$ on
$F$, at cost at most $2\|F-u\|^2+2R_u(T)$. Set
$u=T(L+T)^{-1}F$. Then $\|u\|\le\|F\|$ and
$$
 \|F-u\|^2+T^{-1}E|\nabla u|^2=S_F(T).
$$

**Quantifier check.** On the window targets, a uniform lower
bound by a positive multiple of $a^2\|H\|^2$ for $R_H(T)$ is
therefore equivalent, up to constants, to the same bound
for $S_H(T)$. For $t_0=a/\log(1/a)$ the low observation
bound gives $R_H(t_0)=(1-o(1))\|H\|^2$. The integrated cost
upper bound $2\log(1/a)+O(1)$ is the same test. A lower bound
on the **untruncated** gradient energy alone need not imply
the residual bound for general targets. Very high frequencies
of tiny total weight can supply that gradient energy.

For any $s>0$,
$$
 \frac{\|1_{[sT a^2,\infty)}(L)H\|^2}{\|H\|^2}
 \le \frac{1+s a^2}{s a^2}\frac{S_H(T)}{\|H\|^2}.
$$
Thus on windows with vanishing normalized loss the spectral
mass of $H$ must concentrate below every fixed multiple of
$\beta a^2$. Conversely even a fraction of order $a^2$ above
$T$ would be visible in (1). These tests are about the
specified targets. A slow mode elsewhere in the simulation
does not by itself signal a small physical mass.

## 2. The unhidden scalar control

[The first construction](controls-gapless.md#1-a-scalar-in-local-link-data)
passes the raw weak and strong observation tests. Its soft
coordinate is a sum of half traces with a physical frequency
that can be arbitrarily small. In the model the crossover
near $t\asymp(\beta a^2)^{1/4}$ comes from the four links in
the shortest gauge-invariant reading. Even a slope of four
in a log-precision plot can occur in a free scalar channel.

## 3. Test all additive local readings at once

Here is a conditional separation from that control. In the
actual Wilson setting use a fixed finite physical horizon after
time zero, strictly away from the remote pin. Let $\mathcal A$
consist of sums of polynomials of **fixed** degree, each supported
in a cube of **fixed** lattice side in this horizon. Allow all
locations, all overlaps, arbitrary cutoff-dependent real weights
and square-integrable coefficients depending on the raw remote
pin. Constants depending only on the pin are allowed. The
polynomials are in the real coordinates of the links. Bounds
can depend on degree, range, period and horizon.

Let $f_s$ be a fixed-pin prediction from a separated word,
at the start $s$ of a window. Use readings in the window
on or after $s$, including its first slice. Under the hypotheses
specified below,
$$
 \sup_{G\in\mathcal A,\ \|G\|_2=1}
                 |E[f_s G]|\ \longrightarrow\ 0.              \tag{2}
$$
The bound is uniform over starts in a fixed horizon. One may
normalize $f_s$ by its own norm when the limiting word vector
is nonzero, by [patch.md §5](patch.md#5-application-to-predictions-with-a-pin).
A fixed number of nonlinear functions of the **final sum** is
outside this statement. The same result applies to polynomials
of the raw noisy links at any precision, by first averaging
their independent noises given the field. This preserves
range and degree and can only decrease the norm.

### 3a. The source assumption and a one-reading estimate

Take $r=a^{-3/4+o(1)}$ lattice spacings from the admitted
hierarchy. Assume the centered gauge-invariant local polynomial
$J-EJ$ has centered-cell replication seminorm
$$
                     z_r(J-EJ)\le a^{9/4+o(1)}                 \tag{3}
$$
for each member of the fixed finite template list below, including
its orientation images. It suffices to have any exponent strictly
greater than two. For the plaquette this uses the source estimate
of [scalar.md §1](scalar.md#1-obtaining-a-small-chessboard-seminorm)
at a different interior scale. For a general fixed stencil
we explicitly assume the corresponding estimate. The proposed
source argument is that a gauge-invariant local polynomial in
a contractible fixed box has only a constant jet through
engineering weight three. Tree fixing expresses it in small
loop holonomies. Linear functionals on their Lie algebras
invariant under common conjugation vanish. Each curvature
starts at weight two. This explains the same proposed
weight-three initialization. It does not verify the external
multiscale source hypotheses. We also require the separated
bounded approximations and reflection limits of fixed-pin.md.

Place one centered template inside a time half with the word
and pin outside. The near time seam can be taken $r$ steps
before its anchor and the other seam half a period later,
for sufficiently small mesh at large fixed period. The template
and its reflection then occupy cells centered two cell widths
apart. Conditioning on the two full spatial seams $Q$, the
inside and outside are independent. Site reflection and
the chessboard product bound on the separate link-seam
tiling give
$$
 \|E[J-EJ\mid Q]\|_2^2=E[(J-EJ)\theta_Q(J-EJ)]
                     \le a^{9/2+o(1)} .
$$
The cell orientation reflected here may differ from the
prescribed chessboard orientation. This is why (3) includes
the whole finite list of reflected templates. For a bounded
approximating word $B$ and a coefficient $c(P_{\rm raw})$
the centered word $B-E[B\mid P_{\rm raw}]$ times $c$ is
outside the seams, so
$$
 |E[(B-E[B\mid P_{\rm raw}])c(J-EJ)]|
       \le 2\|B\|_\infty\|c\|_2\,a^{9/4+o(1)} .               \tag{4}
$$
The positive collar of the original word is essential at the
first slice. All the geometry here is fixed in physical units
before taking the mesh limit.

### 3b. Prevent large coefficients from hiding cancellations

Choose an orthonormal product Haar polynomial basis up to
the degree bound, beginning with the constant on each link.
Group identical products before estimating their coefficients.
Write $G=c_0(P_{\rm raw})+\sum_\alpha c_\alpha(P_{\rm raw})J_\alpha$
over distinct nonconstant products. Their number is
$O_{R_{\rm box}}(a^{-4})$. We claim
$$
             \sum_\alpha\|c_\alpha\|_2^2
                        \le C\beta^C\|G\|_2^2 .                \tag{5}
$$
This lower bound on the physical Gram matrix uses the finite
Wilson action alone.

For any fixed number of nearby links, the conditional
expectation of the square of a fixed-degree polynomial on
them, given the entire exterior, is at least $c\beta^{-C}$
times its Haar squared norm. To see this, choose a maximum
of the conditional density. On a product ball of radius
$c/\beta$ around it the density relative to Haar is bounded
below by a positive constant, since only boundedly many
plaquettes change and the maximum is at least one.
On the finite-dimensional analytic polynomial space some
finite jet at identity is injective, by analyticity and
finite dimensionality. Translations preserve the space and
its Haar norm. In exponential coordinates on a ball of
radius $\rho$, the Taylor polynomial through this order $d$
has squared integral at least $c\rho^{3l+2d}$ times the Haar
norm squared for $l$ links. This follows by rescaling the ball
and norm equivalence for ordinary polynomials. The remainder
costs one extra power of $\rho$ in norm. This proves the
comparison uniformly over centers, including for coefficients
fixed by the exterior. Taking an infimum over subtracted
constants proves the corresponding variance inequality.

Color the links with a bounded number of colors so no
plaquette or template contains two of one color. Given the
other links and pin, the links of one color are independent,
and $G$ is a sum of single-link functions there. The expected
conditional variance is at most $\|G\|_2^2$. Bound it below
by the sum of the single-link Haar variances times $c\beta^{-C}$.
Each variance is a sum of squares of local coefficient
polynomials on a fixed neighborhood of that link. Apply the
same expectation comparison to all those neighbors given
their exterior, which includes the pin. Haar orthogonality
now gives the sum of the squared coefficients of all products
touching that link. Sum the colors. Every nonconstant product
is counted at least once, proving (5).

### 3c. Finish the projection bound

For the correlation in (4) we can first average each product
$J_\alpha$ over vertex gauges on its support. The resulting
template is still a polynomial of the same degree, and is
gauge invariant. The pin is remote. Gauge averaging does not
alter this correlation, since $B$ is gauge invariant. Only
finitely many translated shapes occur. Subtract their means,
since the word is centered given the pin. Summing (4) with
Cauchy–Schwarz and (5) costs at most
$$
 C_B\,a^{-2}\beta^C a^{9/4+o(1)}\|G\|_2=o(1)\|G\|_2 .
$$
For a gauge-invariant word the separator prediction given
the full raw pin and raw slice equals the orbit prediction.
The Markov property across those slices replaces the
centered $B$ by its corresponding prediction in the pairing
with $G$. The error in replacing the latter by $f_s$ is
bounded in norm by the reflected approximation error at
time zero, uniformly over the horizon, as in patch.md.
Take the two physical limits before improving $B$. This
proves (2). It also bounds the projection of the smoothed
window target $H$ by $\sqrt D+\sqrt{D/m}+o(1)$ with the
normalization of window.md.

**A degree threshold.** Even without a range restriction,
every polynomial of total degree at most seven in links
within the window reduces after gauge averaging to a sum
of bounded-range terms. The support graph of a monomial
splits into connected components. Its gauge average
factorizes over them. A forest component is constant after
averaging by transitivity on trees. A nonconstant component
therefore uses at least four distinct edges. Two of them
would require degree at least eight. Group the resulting
terms and use contraction of the gauge average in physical
$L^2$ before applying (2). This argument leaves products of
two distant plaquettes at degree eight open. Section 7 covers
the well-separated part under interior source hypotheses.

## 4. A test beyond sums of local observables

[The hidden-sign construction](controls-gapless.md#3-hiding-the-sign)
shows why eliminating every fixed-range additive reading
still leaves a possible gapless singlet. That test uses no
pin side information. Its exact string reading highlights
what to investigate next in a Wilson model, where a long
parallel transport is itself random. No conclusion about
an arbitrary network of such readings follows from (2).

## 5. Can a thin path carry that sign in the Wilson theory?

There is a separate **finite-lattice** obstruction to the
particular string mechanism of control 4. It applies to data in
the future of the prediction, strictly outside the initial
slice on the links being tested. It uses only the fundamental
SU(2) Wilson action. There is no appeal to the source estimates.

Let $I$ consist of $r$ links, no two in a common plaquette.
Call the complementary field $Y$. Conditional on $Y$, the links
are independent, each with a quaternion field of length at most
$6\beta$. Suppose $G$ is separately homogeneous linear in the
four real components of **each** of these links, with arbitrary
coefficients measurable from the other links. Reversing the link
uses quaternion conjugation, a real linear map. Then
$$
 \|E[G\mid Y]\|_2\le
       \left(1-\frac{c}{(1+\beta)^2}\right)^{r/2}\|G\|_2.           \tag{6}
$$
Here and below the moment is for the exact conditional Gibbs
law, including all the staples.

**Proof.** For the one-link law with field length $h$ rotate the
field to the first coordinate $x$. Perpendicular coordinates
have zero mean and zero cross moment with $x$. The largest
squared ratio of mean to root second moment on the homogeneous
linear space is $(E x)^2/E x^2$. Its deficit is
$\operatorname{Var}(x)/E x^2\ge c/(1+h)^2$, since
$h(1-x)$ converges in its first two moments to a gamma variable
of shape $3/2$ and rate one. This follows directly by substituting
in the density proportional to $\sqrt{1-x^2}e^{hx}$ and using
dominated convergence. Continuity covers bounded fields.
The square in (6) matters. A scalar coordinate oriented along
a strong field has fluctuations of order $1/h$ rather than
$1/\sqrt h$. The tensor norm of the expectation functional
is the product of its norms by conditional independence.
This proves (6). The distinction is tested in check_walls.py.

For a single ordered line of length $l$ one gets a sharper
bound. Condition on an independent subset of at least $l/19$
links selected greedily from a path of distinct edges (each
edge has at most 18 plaquette neighbors). Allow an arbitrary
exterior real linear functional of the ordered unit quaternion
product. After conditioning, all fixed factors are isometries.
The conditional mean quaternion has norm at most
$\exp[-c r/(1+\beta)]$ by the product of one-link means and
$1-E x\sim 3/(2h)$. On the other hand the conditional second
moment of any real linear functional of unit coefficient norm
is at least $c/(1+\beta)$ by averaging even just one selected
link. The perpendicular moment is $E(1-x^2)/3\sim1/h$, and
the axial moment tends to one. Thus for this special structure
the norm ratio is at most
$C\sqrt{1+\beta}\exp[-c r/(1+\beta)]$.

**Sums and their limits.** For a real sum of $M$ strings
suppose each has at least $l$ marked links with the multilinear
property, and each pair has at least $l$ links marked in one
on which the other is independent as a function of the raw
field. In this statement the marked links are all interior
to the future and coefficients may not use their own marked
links. Select independent subsets as above. With
$\rho=\exp[-c' l/(1+\beta)^2]$, each string's normalized overlap
with the starting prediction is at most $\rho$, since that
prediction depends only on the starting slice and the pin.
Every pairwise normalized inner product also has absolute
value at most $\rho$. The Gram matrix therefore gives
$$
 \frac{|\langle f_s,\sum_i G_i\rangle|}
      {\|f_s\|_2\|\sum_i G_i\|_2}
     \le \frac{\sqrt M\,\rho}{\sqrt{1-(M-1)\rho}}
$$
when the denominator is positive and each nonzero term
includes its own coefficient. For physical-length paths of
order $1/a$ at logarithmic running, this kills polynomial
families with the stated separation. For strongly overlapping families use the distinct test below.
A nonlinear decoder need not satisfy either test.
A product using the same link twice can even contain a constant.
The flat sign strings in control 4 have no independent noisy
interior of this kind.

## 6. Arbitrarily many paths through narrow sections

The number of paths can be removed from the preceding argument.
For a fixed spatial direction choose different parallel layers
of forward links crossing from coordinate $i$ to $i+1$.
In layer $i$ designate a set of $M_i\ge1$ crossing links.
All designated links must be outside the starting slice and
the pin. Let $Y$ be the entire remaining field. Assume
$G$ is separately homogeneous linear in the **concatenated**
link vector of each layer, with coefficients depending on $Y$.
A sum of any number of paths crossing each designated section
exactly once satisfies this condition when all other factors
avoid those sections. Forward and backward factors are allowed.
No disjointness of the paths is assumed.

Then
$$
 \boxed{\displaystyle
 \|E[G\mid Y]\|_2\le
 \exp\left[-\frac{c}{(1+\beta)^2}\sum_i\frac1{M_i}\right]\|G\|_2 .} \tag{7}
$$
This bounds the correlation with any unit prediction measurable
from $Y$, including the fixed-pin prediction at the start.
It also applies to the small-$D$ smoothed window target by
adding the approximation error of window.md (1). The selector
sets are fixed independently of the field. Conditioning on
data-dependent choices would require a separate argument.

**Proof.** A plaquette containing two links of the chosen
direction uses them in the same layer. Therefore the different
layers are independent conditional on $Y$. Within one layer
write $g=\sum_e b_e\cdot U_e$. For a quaternion field of
length $h\le6\beta$, its conditional covariance has minimum
eigenvalue at least $c/(1+\beta)^2$ by the axial and transverse
moments in §5. The within-layer interaction graph has degree
at most six. Color it with at most seven colors. Condition
further on the other colors and use conditional independence
on one color. The law of total variance, averaged over the
colors, gives
$$
 \operatorname{Var}(g\mid Y)\ge
       \frac{c}{(1+\beta)^2}\sum_e |b_e|^2,\qquad
 E[g^2\mid Y]\le M_i\sum_e |b_e|^2 .
$$
Thus the conditional expectation functional on this linear
space has norm squared at most $1-c/((1+\beta)^2 M_i)$.
The Hilbert tensor product over layers gives (7), even for
an arbitrary coefficient tensor rather than a single path.

**Scale.** For $l\asymp a^{-1}$ sections of maximum width
$M$, the bound vanishes if $M=o(l/(1+\beta)^2)$. In a spatial
tube of radius $w$ links on a single future slice one can take
$M=O((1+w)^2)$. At logarithmic running this includes
$w=o(a^{-1/2}/\log(1/a))$. For a tube also spreading in time,
count the actual cross-sectional links, which can be of order
$w^3$. These sufficient conditions do not require exponential
decay at fixed physical width.

**Multiple crossings.** More generally suppose $G$ belongs in
each section to the space of degree at most $d$ with zero
product-Haar constant coefficient there, for fixed $d$. An
odd total number of crossings in each selected section with
degree at most $d$ suffices by simultaneous sign reversal.
One still obtains
$$
 \|E[G\mid Y]\|_2\le
    \exp\left[-c_d\sum_i((1+\beta) M_i)^{-C_d}\right]\|G\|_2.    \tag{8}
$$
To check this, expand a section polynomial $g$ in normalized
product Haar harmonics, with total degree at most $d$. At most
$C_d M_i^d$ products occur, each with sup norm at most $C_d$.
For $v=g-E[g\mid Y]$ bound its coefficients in decreasing
order of support size. For a nonempty support $S$ of at most
$d$ links, condition on the remaining links in the section.
The variance comparison in §3b, with this fixed number of
links, bounds the conditional $L^2$ norm (over the remaining
links given $Y$) of each nonconstant partial Haar coefficient
by $C_d(1+\beta)^{C_d}\|v\|_{2|Y}$. For a harmonic involving
every link of $S$, this coefficient is the desired constant
coefficient of that product plus terms coming from strictly
larger supports, with multipliers bounded by $C_d$. Starting
at maximal support and subtracting those contributions costs
at most a polynomial in $(1+\beta)M_i$, since the induction
has at most $d$ levels. All nonconstant coefficients of $g$
are therefore bounded by that polynomial times $\|v\|_{2|Y}$.
There is no Haar constant to bound. Summing gives
$\|g\|_{2|Y}\le C_d((1+\beta)M_i)^{C_d}\|v\|_{2|Y}$.
Tensorize as above to get (8).

**How sharp is the loss in (7)?** For independent field-tilted
quaternions in each layer, all tilted along the scalar axis by
$h$, let $\mu,\sigma^2$ be the mean and variance of that
coordinate. The product of layer averages has squared
mean-to-norm ratio
$$
              (1+\sigma^2/(M\mu^2))^{-l}.
$$
As $h\to\infty$, $\sigma^2/\mu^2\sim 3/(2h^2)$. Thus the
combination $l/(h^2 M)$ cannot be improved in order using only
independent layers with bounded single-link fields and the
linear test class. This sharpness example is a comparison
law. It leaves open gains specific to the joint Wilson
distribution, path endpoints and gauge invariance.

### Decision after the tests

A proof via one thin parallel transport, or a coherent sum
with the same bounded-crossing geometry, now has a quantitative
obstruction. The unresolved mechanism is a decoder spread over
a wide region, or one repeatedly crossing the same section.
Disconnected products of separated local loops are another
possibility. An estimate on a single path cannot bound the
best nonlinear decoder. For any proposed next construction,
first record its crossing counts and its dependence on the
complement before trying to estimate its coefficients.

## 7. Products at distant locations

The degree-eight issue left by §3 can be split by separation.
The following argument covers **arbitrary linear combinations**
of products up to any fixed order $d$ if the plaquettes within
each term are well separated. Different terms may overlap
arbitrarily. This costs a stronger spatial uniformity assumption
on the same one-plaquette source estimate, stated explicitly
below. It does not require an external bound on a fused pair.

Index unoriented plaquettes in the window by $i$ and use
$D_i=\operatorname{Re}U_{p_i}-E\operatorname{Re}U_{p_i}$.
Consider sums
$$
          G=\sum_{|A|\le d} c_A(P_{\rm raw})D_A,\qquad
                  D_A=\prod_{i\in A}D_i.                       \tag{9}
$$
Here $A$ is a set, any two anchors in it have periodic sup
distance at least $10r$, and $r$ is as in §3. Include the
empty product. We claim (2) for (9), under the assumptions
below. The separation in physical units tends to zero.

**Source use.** Require (3) for the one-plaquette template
at interior positions with any fixed positive relative
margin, as in [nested.md §1](nested.md#1-a-finite-nested-family).
Enclose the entire window in a time half with one site seam
in the positive collar between the word and the window,
at least $2r$ mesh steps from the latter. Move the other
seam by the same amount to keep it antipodal. Take the
period large enough that the pin and the original word lie
in the opposite half and the window is far from the other
seam. For each product separately, all $2|A|$ anchors
including their reflected images are in distinct cells for
a suitable translated tiling. Indeed the distances exceed
a cell side, and a uniform shift puts each anchor near a
cell boundary with probability at most a dimension constant
times the relative margin. Choose a margin small in terms
of $d$ and use a union bound. Allow a bounded offset for
reflected anchors. The same seam conditioning as in §3
and the chessboard inequality now give
$$
 \|E[D_A\mid Q]\|_2\le a^{(9/4)|A|+o(1)},\qquad
 \|m_A\|_2\le a^{(9/4)|A|+o(1)},\quad
 m_A=E[D_A\mid P_{\rm raw}].                                   \tag{10}
$$
The second inequality follows by Markov screening. In
particular the sum of $m_A^2$ over nonempty admissible sets
up to order $d$ has expectation $O(a^{1/2+o(1)})$ at fixed
period. Call a pin good when this sum is at most one. Discard
bad pins **in the pairing with a bounded witness**, at cost
at most $2\|B\|_\infty \Pr(\mathrm{bad})^{1/2}\|G\|_2$.
No uniform coefficient bound on the discarded pins is needed.

**Coefficient control.** We show that on each good pin
$$
      \sum_{A\ne\varnothing}|c_A|^2
         \le C_d\beta^{C_d} E[|G|^2\mid P_{\rm raw}].          \tag{11}
$$
Use the following three steps, all on the fixed-pin law.

1. For each near-window link $e$, let $\Delta_e$ subtract
   the conditional mean over $e$ given all other raw links.
   For a set $S$ of links sharing no plaquette these are
   commuting projections since the conditional law factors.
   For $1\le l\le d$,
   $$
    \sum_{|S|=l,\ S\ {\rm independent}}
        \|(\prod_{e\in S}\Delta_e)G\|_2^2\le C_d\|G\|_2^2 .
   $$
   To see it, independently mark each available link with
   probability $1/2$, retaining only marks without a marked
   plaquette neighbor. Each eligible $S$ is retained with
   probability at least $2^{-19l}$. Conditional on the other
   links the retained ones are independent. Every summand
   in (9) uses at most $d$ of them. In their centered product
   expansion every orthogonal component thus uses at most
   $d$ coordinates and contributes at most $\binom dl$ times
   to the sum. Average over markings.
2. Fix an admissible $A$ of size $l$. Select one prescribed
   edge of each plaquette to form $S$. A given $S$ arises
   from at most $6^l$ such sets. In a projected summand
   surviving all $l$ subtractions, each chosen edge belongs
   to a distinct plaquette touching that edge. All other
   factors are outside fixed-size neighborhoods of the
   selected edges, by separation. Condition on the exterior
   of the union of these neighborhoods. First integrate
   over the selected edges given their neighbors. The
   single-link variance comparison in §3b tensorizes on
   the selected links, comparing the fully centered squared
   norm to the corresponding Haar-centered norm. Explicitly
   each conditional covariance form dominates the Haar
   covariance form on linear polynomials with constants,
   and so do their tensor products. Terms that miss any
   selected edge are killed. Next apply the finite-neighborhood
   expectation comparison of §3b to the squared coefficients
   in the remaining links of the neighborhoods. The fully
   Haar-centered terms are products of uncentered half traces
   on the touching plaquettes, because integration on a single
   edge kills a trace. Distinct touching choices are orthogonal
   under product Haar by an unshared edge and each such
   product has squared norm $4^{-l}$. For the specific choices
   $A$ the coefficient is exactly
   $$
        \sum_{B\supseteq A} c_B D_{B\setminus A}.
   $$
   The neighborhoods may be taken as all links in plaquettes
   touching a selected edge, including spatial links adjacent
   to the window if needed. They are far from the pin.
   Jensen after integrating the exterior and step 1 give
   $$
     \sum_{|A|=l}
     \left|c_A+\sum_{B\supsetneq A} c_B m_{B\setminus A}\right|^2
        \le C_d\beta^{C_d} E[|G|^2\mid P_{\rm raw}].
   $$
3. On good pins the squared norm of the inner higher-order
   sum, summed over $A$ of size $l$, is bounded by
   $2^d\sum_{|B|>l}|c_B|^2$. Use Cauchy–Schwarz in the
   complementary set $B\setminus A$ and count subsets of
   $B$. Descend from $l=d$ to one. This proves (11).

Combine (10) and (11) for the good-pin pairing of the
bounded centered word with (9). Each order $l\ge1$ costs
at most $C_{B,d}\beta^{C_d}a^{l/4+o(1)}\|G\|_2$ by
Cauchy–Schwarz over the $O(a^{-4l})$ possible sets.
The constant term vanishes, and the bad-pin and reflected
approximation errors vanish as in §3. This proves the claim.

### 7a. Different scales in the same product

**Conditional improvement.** Suppose the interior one-plaquette
bound holds with
$$
             z_j(D_i)\le a^{p\alpha_j+o(1)}
$$
on any required **finite** list of nested sides
$r_j=a^{-\alpha_j+o(1)}$ up to $\alpha_{\max}=3/4$.
Take $p\ge3$. Then the minimum separation in (9) can be
reduced to $a^{-b}$ lattice steps for any fixed
$$
                        b>1/(p-1).                            \tag{12}
$$
In particular $p=3$ suffices for every $b>1/2$. If one
assumes the stronger exponent $3.3$ at all these interior
positions, the threshold is $10/23$. Neither version gives
the endpoint. The other bounded approximation assumptions
remain in force.

**Nearest scales.** It suffices to consider $b\le3/4$.
Choose a small fixed $\delta>0$ and a finite mesh of exponents
starting strictly between $1/(p-1)$ and $b$, ending at $3/4$,
with gaps at most $\delta$. Each point chooses the largest
side $r_j$ with $10r_j$ at most its nearest-neighbor distance
in the product. The first side always fits eventually.
A singleton uses the largest side. Write $\alpha_i$ for
the chosen exponent at anchor $i$. For a suitable common
translation, each anchor and its reflected copy is interior
at its chosen scale by the same union bound as in §7.
The chosen cells are disjoint even across scales, since
each side is at most a tenth of the distance to any other
original anchor and the seams are well separated from the
whole window. Nested tilings transport child cells under
parent reflections. Apply the chessboard inequality at the
largest level and then [the nested product inequality](nested.md#2-the-nested-inequality)
recursively in occupied cells, stopping at a chosen cell.
Consequently for nonempty $A$,
$$
     \|m_A\|_2^2\le\|E[D_A\mid Q]\|_2^2
                         \le a^{2p\sum_{i\in A}\alpha_i+o(1)} .
$$

**Counting.** Direct each anchor below the largest scale to
its nearest neighbor. Break distance ties by a fixed total
order on unordered pairs. The length and tie rank of the
chosen edge strictly decrease on following the arrows unless
the same edge is traversed back. A vertex at the largest
scale is isolated, since it has no neighbor closer than
$10r_{\max}$ and cannot be chosen from a lower scale.
Thus every other component is a tree directed into a mutual
pair. The two members of the pair have identical exponents.
There are only boundedly many graphs, labels and exponent
assignments at fixed $d$.

For each isolated vertex pay $O(a^{-4})$ positions at fixed
period. Its net exponent after the squared saving is
$2p(3/4)-4>0$. For a tree put one member of its pair anywhere
and place the other within ten times the next larger side.
The pair's net exponent is at least
$$
                    4(p-1)\alpha_i-4-4\delta+o(1).
$$
Each further vertex, placed after its parent, has net
exponent at least $(2p-4)\alpha_i-4\delta+o(1)$.
Both are strictly positive for small enough $\delta$, chosen
after the first exponent. The bounded plaquette orientation
counts do not affect these powers. Hence the sum over all
nonempty admissible sets of the squared seam norms is
$O(a^\eta)$ for some $\eta>0$. Use this sum for both the
bad-pin estimate and Cauchy–Schwarz in the final pairing.
The coefficient proof (11) needed only disjoint fixed-size
neighborhoods within a term, and the class is still closed
under subsets. This proves (12).

**Strength of the test.** A mutual pair already incurs the
cost $a^{-4-4b}$ in a shell of radius comparable to $a^{-b}$.
Two individual savings squared give only $a^{4pb+o(1)}$
at that scale. At $b=1/(p-1)$ this argument has no power
to spare. To improve it, a useful target is the response of
the *centered pair together* on a cell much larger than the
pair. This is a limitation of the estimate. It supplies no
evidence for a physical transition at that separation.

**Update.** [The shared-boundary calculation](tensor.md) treats
the centered pair at short distances and supplies a coefficient
argument for mixed local and distant terms at order two. The
required larger-scale pair estimate is still open.

**Remaining geometry.** This covers isolated factors on
macroscopic scales and even some shrinking separations.
Products with all factors inside a fixed lattice stencil
were already covered by §3. The intervening scales,
superpositions mixing the two classes with near cancellation,
and orders diverging with resolution require other estimates.

## Reproducing the checks

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_walls.py`.

* On a Haar link with a linear target, the round-sphere
  eigenvalue is 3. At precision 100, the residual fraction
  computed by integration of the noncentral radial density
  is .029549, versus the (1) lower bound .029126.
* At field strength 1000, the scaled ordered mean loss
  $h(1-E x)$ is 1.499625 and the scaled tensor deficit
  $h^2\operatorname{Var}(x)/E x^2$ is 1.503753. These are
  distinct powers despite the common limit $3/2$.
* A two-layer Gram calculation checks the width loss in §6.
  An exact rational calculation with six biased signs checks
  all 42 coefficients through order three in the triangular
  inversion and the centered projection counts in §7.
  An exhaustive check of three distance classes on up to five
  vertices tests ties and the component count in §7a.
  The external source estimates remain unverified.
* See [the control calculations](controls-gapless.md#4-finite-size-warning)
  for the two Gaussian tests.
