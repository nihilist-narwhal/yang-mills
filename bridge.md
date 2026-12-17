# Predicting across a Wilson time step

**Update.** [One fixed pin](fixed-pin.md) gives an alternative
to the short-arc norm in §4 and the far estimate in §5. It uses
bounded approximations on the opposite side and changes the
path on which near contraction must be proved.

**Conditional result.** There is an exact continuous martingale inside
one discrete Wilson step. Its loss of predictive variance gives a
sufficient *static* inequality on two adjacent spatial slices. The
constant in the implication has no factor counting links, and does
not depend on the magnetic potential. The static inequality itself
can depend on both. We do not have the required bound for 4D gauge
theory. Section 4 gives a periodic version with a separate open norm
estimate. No assertion of priority is intended.

## 1. A bridge that keeps the transmitted signal

Use the normalized real Hilbert–Schmidt metric
$\langle x,y\rangle=\Re\operatorname{tr}(x^*y)/d$ on matrices in
a faithful $d$-dimensional unitary representation, summed over
oriented spatial links (one orientation each). Denote this real
Euclidean space by $W$. Each group element on one link has norm
one. The slice manifold $S$ is the product of the embedded groups,
with induced metric and product Haar measure. In temporal gauge
the Wilson electric weight between spatial configurations is exactly

$$
 k(x,y)=\exp(-\beta\|x-y\|^2/2).
$$

The simultaneous vertex gauge action on $x,y$ extends orthogonally
to $W$. Work on a finite spatial graph. For the moment suppose
the joint endpoints have law

$$
 \mu(dx,dy)\ \propto\ l(x)k(x,y)r(y)\,dx\,dy,\qquad l,r>0,       \tag{1}
$$

with continuous weights. Both the stationary transfer problem and
a time bridge with a remote slice fixed have this form. Introduce
$Z_s$ by a Euclidean Brownian bridge from $x$ to $y$, with noise
variance rate $1/\beta$ in each orthonormal coordinate. In
particular at a single time $0<s<1$,

$$
 Z_s=(1-s)x+sy+\sqrt{s(1-s)/\beta}\,N,\qquad N\sim N(0,I_W).
$$

This is an auxiliary measurement. It takes values off the group.
There is no replacement of the lattice action by a group heat
kernel. Integrating out the bridge gives (1) exactly.

For real $f(y)$ let $u_s(z)=E[f(Y)\mid Z_s=z]$. With $G_t$ the
Euclidean Gaussian density of covariance $tI/\beta$,

$$
 u_s(z)=\frac{\int G_{1-s}(z-y)r(y)f(y)\,dy}
              {\int G_{1-s}(z-y)r(y)\,dy}.
$$

Splitting the Gaussian density shows that past and future are
independent given $Z_s$. In particular $u_s(Z_s)$ is a martingale
with initial value $E[f(Y)\mid X]$. Its quadratic variation gives

$$
 V(1)-V(0)=\beta^{-1}\int_0^1 E|\nabla u_s(Z_s)|^2\,ds,\quad
 V(s)=\operatorname{Var}(u_s(Z_s)).                          \tag{2}
$$

Indeed the path on any closed interior interval is Brownian motion
with the drift $\beta^{-1}\nabla\log(G_{1-s}*r)$, by the Gaussian
transition ratio. The quotient above solves the corresponding
backward equation. Itô's formula gives (2) also on subintervals.
At zero use the smooth quotient. At one use continuous $f$ extended
continuously and boundedly off $S$ as a predictor from $Z_s$,
then $L^2$ density. The argument also works conditional on a pin,
centering variances in each conditional law.

## 2. A comparison on actual group links

Write $g_s(x,y)=E_N u_s((1-s)x+sy+\sqrt{s(1-s)/\beta}\,N)$.
Suppose the two-slice law satisfies

$$
 \operatorname{Var}_\mu(g_s)\le C E_\mu
     (|\nabla_x g_s|^2+|\nabla_y g_s|^2).                     \tag{3}
$$

Only these functions need to be tested. For invariant $f,l,r$
they are invariant under **simultaneous** gauge transformations.
Independent gauge averaging on each end of the step would discard
information. Taking the complete invariant algebra is safe.
Conditional variance in $N$, Gaussian Poincaré and orthogonal
projection onto tangent spaces give

$$
 V(s)\le \big[s(1-s)/\beta+C((1-s)^2+s^2)\big]\,
                E|\nabla u_s(Z_s)|^2 .
$$

In detail, the gradient on $x$ is the tangent projection of
$(1-s)E_N\nabla u_s$, and similarly on $y$ with factor $s$.
Jensen gives the displayed bound. Integrating the differential
inequality for $V$ from (2) proves

$$
 \operatorname{Var}(E[f(Y)\mid X])
 \le e^{-J(\beta C)}\operatorname{Var}(f(Y)),\qquad
 J(b)=\int_0^1\frac{ds}{s(1-s)+b((1-s)^2+s^2)}
       \ \ge\ \frac1{1/4+b}.                               \tag{4}
$$

This avoids division by a possibly zero variance. For conditional
laws given a pin $P$, it suffices that (3) hold with left side
$E\operatorname{Var}(g_s\mid P)$ and the energy averaged over
pins, differentiating only the adjacent pair. This follows by
averaging (2) and the comparison before applying Grönwall.
The same argument permits varying $C$ per step and $s$.
A second, sometimes sharper, test is to bound $V(s)$ directly
by $C_s E|\nabla u_s|^2$ and use $\int ds/(\beta C_s)$ in (4).

## 3. Infinite time at fixed finite spatial volume

Let $T=MkM$ have a positive continuous magnetic factor $M$.
Use the positive normalized ground vector $\psi$ and top eigenvalue
$\lambda_0$. The stationary chain has slice law $\psi^2 dx$ and
transition $Pf=T(\psi f)/(\lambda_0\psi)$. Its adjacent pair has
(1) with $l=r=M\psi$. Uniqueness of the top vector gives gauge
invariance for invariant $M$. The temporal gauge transfer restricted
to invariant functions agrees with the gauge-projected transfer.

If (3) holds for every invariant prediction, (4) bounds the
squared norm of $P$ on the centered physical space. Consequently
the gap in units of inverse physical time satisfies

$$
 m_a\ge J(\beta C)/(2a)\ge [2a(1/4+\beta C)]^{-1}.             \tag{5}
$$

One can test just the top nonconstant invariant eigenfunction for
this implication, if it is known. More usefully, any bound on the
full simultaneous-invariant Poincaré constant suffices without
knowing the eigenfunction. In contrapositive form, a vanishing
physical gap along such lattices forces predictors with unbounded
$a\beta$ times their variance-to-gradient ratio. There is no need
to guess a particular glueball channel. Passing to a reconstruction
from periodic boxes requires additional care.

## 4. Periodic first, then infinite volume

Here is one way to respect the order of limits in the
[construction under discussion](sources.md). Take a time circle
of length $R=2L$, with quarter periods on lattice sites. Cut at
the pin $P$ at time $-L=L$. The physical chain has kernel $T$
averaged over vertex gauge transformations on one argument.
Indeed each step's temporal links integrate to exactly this
average. Conditional on a pinned orbit one obtains a Markov
bridge of orbit states. For a single step in that bridge one can
lift the endpoints to representatives with density (1). The
incoming and outgoing averaged kernels from the pin, times the
magnetic half weights, give $l,r$. Averaging $k$ on its last
argument restores the physical joint law on orbits. For an
invariant future prediction conditioning on the lifted $X$
therefore gives the same function as conditioning on its orbit.
No temporal gauge fixing around a closed circle is assumed.
Use words that factor into the separated arcs, allowing temporal
links within the words, and keep insertion supports off the cuts.

Place a real word $F$ to the left of time $-t$ and its reflection
$\theta F$ to the right of $t$, with fixed positive collars at
these cuts. For example translate a fixed word supported in
$[-d,-c]$, $0<c<d$, by $-t$. Take $t+d<R/4$. Write

$$
 A=E[F\mid P,X_{-t}],\quad B=E[\theta F\mid P,X_t],
 \quad W=E\operatorname{Var}(A\mid P).
$$

Here $X$ denotes complete spatial orbit data. Reflection gives
the same $W$ for $B$. Conditional on the pin, propagate $B$
backward from $t$ to $-t$. Equation (4) at each intervening step
and Cauchy–Schwarz give

$$
 |E[F\,\theta F]-\|E[F\mid P]\|_2^2|
 \le W\exp\left[-\tfrac12\sum_{j=1}^{2t/a} J(\beta C_j)\right]. \tag{6}
$$

Indeed the conditional product is computed using $A,B$ by the
Markov property. Their conditional means agree by reflection.
Subtract these before computing the covariance. All constants
may be tested on the actual propagated functions. For complex
words reflect with conjugation and use the corresponding squared
norms.

The pin term can be removed **without a growing-separation
limit on the torus**. Choose any fixed $D>d$, with $R$ sufficiently
large that $L>t+D$. Use the antipodal pair of slices
$Q=(X_{-t-D}, X_{-t-D+L})$. The pin is in the complementary half
to $F$. Thus $E[F\mid P]=E[E[F\mid Q]\mid P]$. Reflection
$\theta_Q$ across those two slices gives

$$
   \|E[F\mid P]\|_2^2 \le \|E[F\mid Q]\|_2^2
                        = E[F\,\theta_Q F].                  \tag{7}
$$

The last expression has a fixed separation for each $D$. First
take the continuum limit, then the volume subsequence at fixed
$t,D$. For words filtered by a fixed time difference the limiting
vector has zero projection onto $\ker H$. Now send $D$ to infinity
in the upper bound. The spectral theorem alone gives zero, even
in a mixture. This step requires positive time reconstruction for
the reflected words, including reflection about the other side
of the word. A time difference works in both orientations.

Here are two sufficient **open** estimates.

* $W$ has iterated limsup at most $K_F e^{o(t)}$ as $t\to\infty$,
  for a family whose limiting states span densely off zero energy.
  The constant may depend on the word. This asks for control after
  a collar. The bare pointwise second moment need not be bounded.
* $a(1/4+\beta C_j)\le K$ uniformly along the required steps,
  with one $K$ for the family. A lower bound on the sum in
  (6) linear in $t$ works as well.

Then (6) gives an exponential bound $K_F e^{-t/K+o(t)}$
on reflected expectations at separation $2t$ after the limits.
Spectral positivity and density yield a gap at least $1/(2K)$
in the limiting positive-energy sector. This conclusion presumes
the stated identification with the reconstructed matrix elements.
It is independent of the sufficient [visibility test](visibility.md)
and bypasses its choice of fixed readings.

## 5. Moving both cuts avoids the short-arc norm

There is a different sufficient test that uses only observables
with a bounded norm from reflection. It trades the first open
estimate in §4 for a **relative** comparison of two nonnegative
losses. Use a fixed physical stride $b>0$, independent of the
lattice spacing. Let $F$ be a gauge-invariant filtered word in
$[-d,-c]$. Write
$$
 H(x,y)=\|E[F\mid X_x,X_{-y}]\|_2^2,\qquad x\ge0,\ y>d .
$$
Use $x=0,b,2b,\ldots$ and $y=L-x$ with $L$ large. All cuts in
these notes are on lattice slices, with convergent rounding and
exact antipodes. Each word lies strictly inside its arc.

Starting with the two antipodes, move the near cut outward first.
Then move the far cut inward, restoring antipodes. Put
$$
 N=H(x,y)-H(x+b,y),\qquad
 A=H(x+b,y-b)-H(x+b,y).
$$
Both are nonnegative by conditional independence and projection.
For example the predictor at $(x+b,-y)$ is the conditional
expectation of the one at $(x,-y)$ given the new cuts. For $A$
start instead at $(x+b,-y+b)$ and condition on $(x+b,-y)$.
Each loss is the expected squared difference of these predictors
in the same gauge ensemble. In particular

$$
 H(x+b,L-x-b)=H(x,L-x)-N+A .                                 \tag{8}
$$

The two antipodal values are reflected two-word correlations.
The intermediate value is bounded by both. Neither bare contact
moments nor a short-arc bound on $W$ enters.

Suppose (4) gives a product of variance contractions at most
$q<1$ along the near stride with the far pin fixed, uniformly in
$x$ and the filtered family in the required limits. For example
the bound in §4 gives $q=e^{-b/K}$ up to rounding. Then
$$
 N\ge (1-q)(H(x,y)-\|E[F\mid X_{-y}]\|_2^2).
$$
The pin term vanishes as in (7). For fixed $x$ and arbitrarily
large fixed $D>x+d$, choose antipodes $D,L+D$ modulo $2L$.
The half $(D-L,D)$ contains $F$ and excludes $-y=x-L$.

**The additional open comparison** is
$$
 \limsup_{R\to\infty}\limsup_{a\to0}(A-\theta N)\le0
 \quad\text{at each fixed }x,\quad 0\le\theta<1,               \tag{9}
$$
with the volume subsequence understood and one $\theta$ for the
family. Equations (8)–(9) give a limiting contraction factor
$1-(1-\theta)(1-q)$ per stride. This proves a gap of at least
$$
 -\frac1{2b}\log[1-(1-\theta)(1-q)]
$$
under the same reconstruction and density hypotheses. Only the
outer antipodal norms have to converge separately. This test is
stronger than merely showing $A$ small in absolute terms as $x$
grows. It is possible that a remote slice carries information
jointly with a near slice that it cannot predict alone. The pin
argument (7) does not rule that out. Establishing (9) by first
assuming exponential mixing would be circular.

### A better choice for (8). Keep the raw word

**The moving-cut argument needs no time difference at all.**
This distinction matters in the experiment below. Use the same
right-hand reflection for the pin estimate as for $H(x,L-x)$.
For a raw word let $u$ be its limiting vector based at the cut
at zero and $p=\|\mathbf1_{\{0\}}(H_{\rm phys})u\|^2$. Then
$$
 h(x)=\lim H(x,L-x)=\|e^{-x H_{\rm phys}}u\|^2,\qquad
 \limsup \|E[F\mid X_{-y}]\|_2^2\le h(D)
$$
in the same iterated sense. The second inequality follows from
the antipodes $D,L+D$ above. Take $D\to\infty$ to bound the pin
by $p$. This is a one-sided estimate, which is enough because
the pin term is subtracted in the lower bound for $N$. Therefore
$$
 h(x+b)-p\le [1-(1-\theta)(1-q)](h(x)-p).                    \tag{10}
$$
Here (9) and the near contraction are to be tested on **raw**
words. For density project their dense span orthogonally off
$\ker H_{\rm phys}$. The projection may have any rank. The
factor in (10) must work throughout a dense generating family,
though one need not test its linear combinations for the
spectral conclusion. We have not used factorization of the
zero-energy sector. The quantity $p$ never has to be estimated
on the lattice. This argument does not require that the vacuum
projection of a word and of its opposite orientation coincide.
