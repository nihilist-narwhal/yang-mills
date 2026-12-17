# What survives noisy short loops?

[Map](proof-map.md) · [Geometry](relative.md) · [Local comparison](tensor.md) · [Decoder experiment](check_noise_loops.py)

The first two scales are different. At weak coupling the Gram data
have size $1/\beta$ after subtracting the flat value. **Handedness**
appears one order later, at $\beta^{-3/2}$. But nearby frames can
agree on their *relative* signs using just the larger signal. This
lets them vote on the smaller one.

## 1. Statement and scope

Take the isotropic four-dimensional SU(2) Wilson torus of
[tensor.md §3](tensor.md#3-a-finite-wilson-transfer-with-a-scale-cutoff),
with $n=\lfloor\beta^{1/64}\rfloor$, side at least $n^2$ in
lattice steps and $\beta\to\infty$. Observe one spatial slice.
Each distinct square and each distinct pair of squares sharing an
edge, as in [relative.md §1](relative.md#1-a-length-six-generating-set-up-to-the-center),
gives one scalar $Y_i=Q_i+\sigma Z_i$ with independent standard
normal errors, independent of the field. Reusing a trace reuses
its noise. Set
$$
  e=\beta^{-1/2},\qquad \tau=\beta\sigma,\qquad
  \lambda=\tau/e=\beta^{3/2}\sigma .
$$
Choose the three positive coordinate faces $(12,13,23)$ based at
the origin with those orientations. Let $\chi$ be the sign of the
ordered determinant of their three imaginary quaternion parts.
It is gauge invariant. We study its **optimal** success probability
$P_r$ using every reading supported in a spatial cube of radius $r$
about the origin. Lattice radii are used throughout §§1–4.

**🟢 Wilson block theorem.** There is an absolute $\delta>0$ such
that for a sufficiently large constant $r_0\le r\le\beta^\delta$,
$$
\begin{aligned}
 \lambda/r^{3/2}\to\infty &\quad\Longrightarrow\quad P_r\to 1/2,\\
 P_r\to 1 &\quad\Longleftrightarrow\quad \lambda/r^{3/2}\to 0 .
\end{aligned}                                                     \tag{1}
$$
When the ratio stays between two strictly positive constants,
success stays bounded away from both $1/2$ and $1$. We do not
identify the exact limiting curve. The exponent $\delta$ here may be extremely small. We do not give a
useful numerical value. In particular for $r\to\infty$ in range and
$1\ll\lambda\ll r^{3/2}$ **every fixed neighborhood fails while
the growing block succeeds**. This is a gauge-invariant local bit,
with no assertion about its overlap with a physical state.

**🟢 Whole-slice obstruction.** If $\tau\to\infty$, every bounded
gauge-invariant target $|H|\le1$ on a fixed lattice patch has
$\|E[H\mid Y_{\rm entire}]-EH\|_2\to0$, uniformly over such targets.
This includes fixed positive trace noise. Section 4 also gives a
nonvanishing scalar test at bounded $\tau$.

**🟡 Physical test.** With the additional hypotheses of
[relative.md §4](relative.md#4-the-gap-test-can-use-only-the-short-loop-arrays),
sufficiently small polynomial noise on both cuts preserves its
spectral rate. **🔴** The corresponding result at fixed noise
for physical words remains open. The first two conclusions concern
a microscopic target. No claim of a positive mass follows.

## 2. Why every decoder needs enough sites

We detail a change of gauge in the finite comparison. Bounding
tree-gauge potentials by a growing loop length here would lose
powers of the radius in (1).

Take a four-cube $B$ of side $R\asymp r$ containing the readings
with room for their stencils. By [tensor.md (6)](tensor.md)
and the discarded chart probability there, the Wilson marginal
is within $O(R^2\sqrt{\log\beta/n}+n^{-3}\log\beta)$ in total
variation of the following model. Restrict the ambient free
Gaussian curl to $B$, calling it $F$. On the exact curls in $B$
its covariance satisfies $cI\le\Sigma\le I$ by [patch.md (5)](patch.md).
Use three independent colors. Find the tree potential of $F$,
exponentiate its edges at scale $e$, and supply independent vertex
frames. For invariant experiments omit the frames. Cube size can
be rounded up to a multiple of four.

### A bounded-variance choice of potential

Replace the tree potential by the minimum Euclidean norm potential
$W=LF$ with $dW=F$. This changes the invariant experiment by $o(1)$
in total variation for $R\le C\beta^{1/1024}$. Here and below $d$
is the linear curl. First, $\|L\|\le CR$ by the cochain estimate in
patch.md. Each component of each $W_l$ has variance at most $C$.
Indeed $LL^*$ is the inverse curl Laplacian on the complement of
gradients, zero on gradients. It is dominated by the inverse full
one-cochain Laplacian. The normalized product sine/cosine eigenvectors
of that operator have entries at most $CR^{-2}$ and eigenvalues at
least $c|j|^2/R^2$, with $0<|j|\le 2R$ (the edge direction has no
zero mode). Thus its inverse diagonal is bounded by
$CR^{-2}\sum_{0<|j|\le 2R}|j|^{-2}\le C$.

To justify total variation, tree-gauge the links $\exp(eW_l)$
along the original tree, take their principal logarithms divided
by $e$ and apply $d$. Call the result $T(F)$. Its linearization
at zero is the identity since tree gauge subtracts a gradient.
On $\|F\|\le M=\beta^{1/64}R^2$ each fundamental word has at most
$CR^4$ factors and the sum of their exponent norms is $O(eR^5M)=o(1)$.
For each word the second differential of the scaled logarithm is
bounded by $Ce R^{10}$ in operator norm. Indeed each differentiated
factor costs $Ce R$, there are at most $CR^8$ ordered pairs,
the unperturbed factors are unitary, and the logarithm has bounded
first two derivatives near identity before dividing by $e$.
Taking all coordinates and applying the bounded incidence matrix gives
$$
 \|DT-I\|\le Ce R^{12} M,\qquad
 \|T(F)-F\|\le Ce R^{12} M^2 .
$$
Hence $T$ is injective on that ball by the segment estimate.
Its absolute log Jacobian is $O(e R^{16}M)$, and the change in
Gaussian log density is $O(e R^{12}M^3)$ by the covariance lower
bound. Both tend uniformly to zero. The ball has probability
$1-o(1)$ by the second moment. Change of variables on it gives
overlap $1-o(1)$ with the original Gaussian law, including the
normalization on the image. The tree potential of $T(F)$ recovers
the tree-gauged links after exponentiation. This proves the replacement.
It applies to the *joint* target and readings before adding noise.

### Give the decoder the field up to a common sign

In the replacement law, $F$ and $-F$ are equiprobable conditional
on the unordered pair. The target signs are opposite with probability
$1-o(1)$. Indeed the scaled imaginary parts are the three curls
plus $O_{L^2}(e)$ by bounded moments of $W$, and the three curls
have uniformly nondegenerate joint Gaussian law. More generally,
all twelve faces at a vertex have this property since each has
an outer edge used by no other face in the star. Apply the covariance
lower bound on exact curls, or prescribe their values using these
twelve edges at bounded cost.

Every trace has zero linear term and an even quadratic term in
$eW$. Taylor's formula along the one-parameter product, with third
derivative bounded by the cube of the sum of the edge norms, gives
$$
 E\|Q(F)-Q(-F)\|^2\le C e^6 r^3 .
$$
Even with the unordered pair supplied, the optimal binary Gaussian
test on the opposite-sign event succeeds with probability
$\Phi(\|Q(F)-Q(-F)\|/(2\sigma))$, where $\Phi$ is the standard
normal distribution function. Jensen on the positive half-line gives
$$
                  P_r\le \Phi(C r^{3/2}/\lambda)+o(1) .          \tag{2}
$$
This proves the first line and necessity in the second line of (1).
It also explains why the lower bound concerns a *block*. Supplying
the rest of the actual Wilson field would change the binary test.

## 3. A decoder that attains the scale

Work with normalized deficits $(1-Y_i)/e^2$ of noise level $\tau$.
Generate two independent readings conditional on the links by
adding and subtracting the same fresh $N(0,\tau^2)$ noise per
coordinate. Each copy has noise level $\sqrt2\tau$. Assume
$\lambda=o(r^{3/2})$.

**Local coordinates.** With exact deficits recover the vectors
$v_p=\operatorname{Im}P/e$ in an orthogonal frame at each vertex
by the Gram completion of relative.md. For two faces oriented
along the same ray, the dot product in terms of their deficits
$z_i,z_j$ and the pair deficit $z_{ij}$ is
$z_i+z_j-z_{ij}-e^2z_i z_j$, and the squared length is
$2z_i-e^2z_i^2$. Apply orientation signs as needed. Use Cholesky
on the three core faces with positive determinant. Thus the
frame change $R_x$ from true to reconstructed coordinates has
$\det R_x=\chi_x$, the local target sign. For each edge $xy$ solve
the shared-vector equations by least squares, obtaining at exact
data
$$
                  M_{xy}=R_x\operatorname{Ad}(U_{xy})R_y^T .
$$
Choose a fixed first mixed face to set the unsigned normal height at
each positive ray, use the height product for the second, minimize
the sum of squared mixed-pair discrepancies over the eight branches,
then solve the remaining faces by least squares. This specifies
smooth formulas locally wherever the winning branch is strict and
pivots are positive. Use any fallback on failure.

**Uniform pilot reliability.** We spell out why a small *power*
range of radii is allowed. At a single star take as margins the
absolute triple determinants of scaled vectors and the nonzero
wrong-branch discrepancies in [relative.md §1](relative.md),
clearing denominators for plane reflections. For each wrong
branch choose a negative ray on which its two maps differ as
rational functions. The discrepancy polynomial is nonzero by
the free choice of the mixed vectors. Include the finitely many
neighboring stars needed for a score. At Gaussian curls each
individual star has a uniformly bounded Gaussian density with
uniform Gaussian tails as shown above. For some $c>0$ the probability
of a margin below $u$ or a vector longer than $1/u$ is $O(u^c)$.
For example rotate so the leading coefficient of a nonconstant
polynomial in the first coordinate is a nonzero constant. Condition
on the others and cover the small-value set by intervals about the
real parts of its roots of radius $C u^{1/\deg}$. The conditional
Gaussian density is uniformly bounded.

Take $u=\beta^{-b}$ for a sufficiently small fixed $b>0$. The
replacement at a **fixed** cube and the $O_{L^2}(e)$ vector errors
transfer the good margins (up to factors of two) with failure
$O(\beta^{-c_b})$ for some $c_b>0$. Indeed in that cube the
change-of-variables and tail errors above decay by powers, and
polynomial derivatives on a ball of radius $2/u$ cost fixed
powers of $1/u$. Gauge rotations of a whole star preserve the
tests. On good inputs all formulas, their first two derivatives
and the inverse branch gaps cost at most $C u^{-D}$ for some
fixed $D$, in a ball of radius at least $c u^D$ in deficit
coordinates. This follows by finite composition of arithmetic,
positive square roots and inverses. Core and least squares pivots
are bounded below by powers using the triple determinants, as
are the normal heights. Cleared discrepancies bound the residual
gap after division by at most a polynomial. Shrink the radius
by another fixed power if needed to retain these bounds and the
sign of every edge determinant.

Choose $b$ small enough that $bD<1/8$ and then $\delta>0$ small
enough that $3\delta<c_b$ and $\delta<1/1024$. A union bound
over $O(r^3)$ stars and the Gaussian pilot errors (maximum
$O_P(\tau\sqrt{\log\beta})$) now guarantees all relative signs
are correct with probability tending to one. Indeed
$\tau=o(e r^{3/2})$. Along any spanning tree of the interior
multiply $\operatorname{sign}\det M_{xy}=\chi_x\chi_y$ to get
$\chi_0\chi_x$. There is no multiplication of approximate
continuous rotations along this tree.

**Absolute sign.** On a fixed local stencil form the product
$H_x$ of the four reconstructed edge maps around face $12$,
using transposes on reverse edges. Write $[w]_\times z=w\times z$
and $\operatorname{ax}([w]_\times)=w$. In the reconstructed frame
write $v$ for the scaled vector of that face and $p_0$ for its
scalar. Then
$$
 S_x=\frac{\operatorname{ax}(H_x-H_x^T)\cdot v}
                 {4p_0|v|^2}= e\chi_x .                       \tag{3}
$$
Indeed conjugating the quaternion rotation by an orthogonal map
multiplies its axial vector by the determinant in addition to
rotating the vector. The scalar $p_0=1-e^2 z$ tends to one.

Use a deterministic subgrid of $m\asymp r^3$ disjoint score
stencils with paths in the interior to the origin. For any
$\eta>0$ keep only stencils whose pilot lies safely inside smooth
charts with bounded derivatives through order two, with constants
depending on $\eta$ alone. More explicitly impose fixed small
positive lower cutoffs on all algorithm pivots, winning gaps,
$|p_0|$ and $|v|$, and a large fixed upper cutoff on all deficits.
By the single-star argument and a finite union these can be
chosen so that an individual pilot fails with probability at
most $\eta$ for large $\beta$. At least half survive except
with probability $2\eta$ by Markov. With probability $1-o(1)$
the pilot is uniformly close to the clean deficits, so a fixed
neighborhood of every retained clean stencil stays smooth by
compactness with slightly relaxed thresholds.

Compute (3) on the **second** copy, returning zero outside a
small fixed ball about the pilot within that chart. Conditional
on the field and a good pilot, the score has bias $O_\eta(\tau^2)$
and variance $O_\eta(\tau^2)$ by Taylor expansion and the Gaussian
tail outside a fixed ball about the clean input. Multiply by the
pilot relative signs and average. Conditional independence on
the disjoint stencils bounds the variance by $C_\eta\tau^2/m$.
The bias is $o(e)$ since $\tau^2/e=o(e r^3)$, and the standard
deviation is $o(e)$ by assumption. Taking the sign succeeds
except with probability at most $2\eta+o(1)$. Let $\eta$ decrease
last. Randomization cannot improve on the optimal decoder. This
proves sufficiency including bounded radii.

**At the crossover.** If $\lambda/r^{3/2}\le A$ with $A>0$
fixed, the same pilot argument works. Fix $\eta<1/4$ and return
a fair guess when fewer than half the stencils pass. On a good
pilot with enough stencils, linearize the averaged vote in the
second noise. Conditional on the clean field and pilot, the linear
term is centered Gaussian with standard deviation at most
$C_\eta A e$. The mean absolute remainder is $O_\eta(\tau^2)=o(e)$
by the same chart argument. Thus conditional success is at least
$\Phi(1/(2 C_\eta A))-o(1)$ by allowing $e/2$ for the remainder.
The event of enough votes has probability at least $1-2\eta-o(1)$,
and undetected bad pilots cost $o(1)$. This gives a strictly
positive advantage. Equation (2) keeps success strictly below one
when the ratio is bounded below away from zero.

## 4. All sites, one local target

Take the screening cube of side $4R$ in [tensor.md (5)](tensor.md)
around a patch of side $k$. Even reveal the raw exterior there.
It screens all readings except at most $C R^3$ on the slice,
counting every sensor touching the interior. Replace these latter
readings by $1+\sigma Z_i$. At fixed $R$ the total variation cost
on the entire joint law, including the field, is bounded by
$$
 E\min\{1,C\|(1-Q)_{\rm near}\|/\sigma\}\to0
 \quad\text{if }\tau\to\infty .
$$
Indeed the finite vector $\beta(1-Q)_{\rm near}$ is tight by §2
and the quadratic Taylor bound. The rest of the observations,
given the raw exterior, need only independent noise. Under the
replacement law the prediction norm for $H-EH$ is therefore at
most $C[(k/R)^4+R^2\sqrt{\log\beta/n}]$. Its **square** changes
by at most a constant times the TV cost, by optimizing
$E[2(H-EH)g-g^2]$ over observed $|g|\le2$. Send $\beta$ to
infinity first and $R$ to infinity second. This also permits an
arbitrary remote raw pin outside the cube. For $\chi$, the mean
vanishes in the limit by §2.

Conversely if $\tau\le C$, even one square retains information
about its bounded scalar $H=\exp[-\beta(1-Q_p)]$. In any
subsequence one can pass to limits of $\tau$ and the finite
Gaussian covariance in §2. The deficit converges in law after
scaling to $D=|F_p|^2/2$ with variance parameters bounded away
from zero and infinity. The limiting covariance of $H$ with
$\arctan(\beta(1-Y_p))$ is strictly negative. Indeed $e^{-D}$
is decreasing and the noise-averaged arctangent strictly increasing
in $D$. Compactness gives a uniform nonzero prediction norm.
If $\tau\to0$, clipping the noisy deficit at zero before exponentiating
even gives vanishing mean squared error. This local test explains
the distinction between quadratic size and cubic sign.

## 5. Both physical cuts

Now use the physical setup of [relative.md §§4–5](relative.md),
including the bounded invariant witnesses, the order of limits,
logarithmic running and the once-randomized pin. Give both
cuts independent sensor noise. At fixed physical period the
number of readings is $O_L(a^{-3})$.

* If $\sigma\sqrt{\log(1/a)}=o(a^K)$ with $K$ from the stability
  proof there, the maximum error is $o_P(a^K)$. Draw two independent
  clean endpoint pairs from the posterior given all noisy readings.
  Each has the correct joint marginal with the readings. With
  probability $1-o(1)$ both are good and their trace arrays are
  within $o(a^K)$ of each other, in the sense of convergence in
  probability after scaling. The deterministic modulus of §5 there
  applies. The mean conditional variance of each bounded off-cut
  clean predictor given noisy data is half the mean square
  difference of these replicas, hence $o(1)$. This avoids a
  rounding-boundary assumption. Apply the same projection argument
  as in relative.md (5) to the word minus its bounded witness.
  The averaged noisy projection retains the same limiting norm
  at fixed time. The pin-only term still vanishes by projection.
  Thus the spectral identity there holds with noisy data.
* A coarse opposite endpoint is $\sigma\gg a^{-3/2}$. Replacing
  all readings by independent pure noise costs $O_L(a^{-3/2}/\sigma)$
  in TV by boundedness. The bounded witness predictions then
  approach their constants in second norm and the two-cut gain
  vanishes by the same approximation. This endpoint requires
  noise growing with the physical site count.

The missing test between them concerns a **physical** source $B$.
For a bounded real witness one concrete diagnostic at finite
cutoff is to observe the concatenated cuts at precision $s$ as
$dY_i=Q_i\,ds+dW_i$ with independent Brownian motions. The endpoint
is sufficient by the Gaussian likelihood. Writing $E_s$ and
$\operatorname{Cov}_s$ for posterior quantities,
$$
 \operatorname{Var}(E_s B)=
 \int_0^s\sum_i E\,\operatorname{Cov}_u(B,Q_i)^2\,du .
$$
Differentiate the normalized likelihood
$\exp(Q\cdot Y_u-u\|Q\|^2/2)$ by Itô's formula. The posterior
mean has integrands $\operatorname{Cov}_u(B,Q_i)$ against the
innovation martingales $dY_i-E_u Q_i\,du$, with identity bracket
density. Isometry gives the formula. Subtract the pin-only
experiment's own integral for the net gain. The integrands use
different posteriors. Small *unconditioned* overlaps control only
the starting point. The sharp next question is whether the sum
integrated up to fixed $s=\sigma^{-2}$ vanishes for the physical
witnesses. A nonzero limit would exhibit a genuinely collective
decoder. Either outcome still needs a physical time decay estimate.

## 6. Finite stress test

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_noise_loops.py`.
The seeded experiment uses **one synthetic field** on an $8^3$
periodic lattice. Links are exponentials of independent standard
Gaussian three-vectors times $e=10^{-7}$. It is a check of the
geometry and a deliberately fragile estimator. No Wilson fields
are sampled and no large-volume fit is made.

There are 21 noisy scalars per site, three square traces and
six detour pairs on each of three positive edges. The code uses
squared quaternion distances to form clean deficits without
subtractive cancellation. It checks the Gram indexing against
the hidden vectors and recovers all clean relative signs.
Doubling the amplitude multiplies the Euclidean distance between
the readings of the field and its Lie-algebra reversal by
$8.0000000003$, checking the cubic term.

The implementation uses polar alignment, all overlapping scores,
and inverse jitter-variance weighting estimated with 12 perturbations
of the pilot, with a 0.01 variance floor in units of $S/e$.
It drops the factor $1/p_0$ in (3), indistinguishable from one
at this amplitude. It simulates the two independent copies from
§3 directly with the $\sqrt2$ noise factor. A pilot is held
fixed across 96 independent second readings per level.

| $\sigma/e^3$ | Individual votes correct, averaged over sites and trials | Pooled correct | Clip votes at $10\sigma/e^3$ in units of $S/e$ |
|---:|---:|---:|---:|
| 1 | 61.9% | 96/96 | 96/96 |
| 5 | 53.6% | 96/96 | 96/96 |
| 20 | 50.6% | 33/96 | 76/96 |

**Sensitivity.** Reusing the second readings with eight further
pilot draws at the highest noise gave clipped results from 1 to
84 correct out of 96. A gate discarding apparently extreme pilot
scores did not cure the worst run. Relaxing the tree labels for
32 steps by averaging each label with its six signed neighbors
reduced that run's alignment errors from 56 to 1 out of 512.
Clipped success stayed at 1/96. Further capping weights at their
95th percentile raised it to 37/96 but weakened some good runs.
Thus the sign alignment diagnostic alone can be misleading.
These adjustments were explored on the same data and have no
out-of-sample performance claim. The asymptotic construction in
§3 uses disjoint stencils and fixed regularity cutoffs instead.
