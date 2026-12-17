# Following all observation precisions with one operator

**Question.** Can one control the loss of near-cut predictive
variance without a worst-case bound over individual magnetic fields
or replica pairs? Here is an alternative. Average the conditional
covariance forms over the observations **before** finding the worst
input. This preserves products exactly. On the free transverse
gauge modes one quadratic color singlet is worst throughout the
path. For the interacting Wilson law we obtain convergence of the
full integrated bound in a fixed open spatial box at weak coupling.
The physically scaled, increasing-volume inequality remains open.

## 1. The comparison

Use [the sum observation](observation.md), with normalized
precision $s=t/\beta$. Take the Hilbert space of $L^2$ functions
of the pin and the physical first slice, orthogonal to functions
of the pin alone. Without a pin just remove constants. Set
$$
 \langle f,K_s f\rangle=\|E[f\mid P,Z_{\beta s}]\|_2^2,\qquad
 B_s=I-K_s .
$$
These are averaged forms, defined by polarization. We have
$K_0=0$ on this space and $0\le K_s\le K_u\le I$ for $s\le u$,
by degradation of the Gaussian observation. In the stationary
symmetric problem $K_1$ is precisely the ground-state transfer
on this space by the two-copy identity in observation.md.
At a given pin only the final conditional independence is needed.

Define
$$
 d(s,u)=\sup_{f\ne0}
 \log\frac{\langle f,B_s f\rangle}{\langle f,B_u f\rangle},
 \qquad D_\pi=\sum_{[s,u]\in\pi}d(s,u)                         \tag{1}
$$
for a partition of $[0,1]$. Infinite costs are allowed. The
denominator is positive on nonzero inputs at finite lattice size
because all posterior densities are strictly positive. Equivalently
$d$ is the least $c$ with $B_u\ge e^{-c}B_s$. Refining increases
the cost weakly, because the maximizing input can change. By (2)
of observation.md the continuous comparison uses
$$
 C(s)=\sup_f\frac{\beta E\|\operatorname{Cov}_{\beta s}(f,X+Y)\|^2}
                         {E\operatorname{Var}_{\beta s} f}.
                                                               \tag{2}
$$
The norm in the numerator is in the real ambient space. Then
$d(0,1)\le D_\pi\le\int_0^1 C(s)\,ds$. In finite-dimensional
smooth discretizations with $B_1>0$ the last integral is the
fine-mesh limit by the generalized Rayleigh quotient and uniform
differentiability. We need no exchange of mesh and cutoff limits.

For the near-cut test, $D_\pi$ can replace $I_j$ in
[observation.md (3)](observation.md#2-a-test-that-does-not-use-the-incoming-word)
on each step. The expected conditional variance left after
observing the second slice is at least $e^{-D_\pi}$ times the
starting one. One needs the **sum of these fractions** over a
physical stride bounded below. The single-interval version in
the stationary case merely rewrites a spectral estimate. The
point of subdivision is to seek bounds involving only a small
change of precision. [Far recovery](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm)
is a separate issue when moving both cuts. The
[fixed-pin alternative](fixed-pin.md) bypasses that estimate
if the cost bound holds along the corresponding trajectory.

## 2. Exact tensorization

For independent pairs, independent noise and a separate physical
observable space in each component, the cost on any one interval
is exactly the maximum component cost. To see this include the
constants temporarily, extending each $K_s$ by the identity there.
Conditional expectation factors, hence $K_s^{\rm prod}=\bigotimes_i K_s^i$.
If $c$ bounds every component cost and $p=e^{-c}$, then
$$
 K_u^{\rm prod}\le\bigotimes_i[(1-p)I+pK_s^i]
              \le (1-p)I+p\bigotimes_i K_s^i.
$$
The first inequality uses positivity and tensor monotonicity.
For the second diagonalize the commuting tensor slots. For
$0\le z_i\le1$, $\prod_i(1-p+pz_i)$ is convex on $[0,1]$
as a function of $p$ (all terms of its second derivative are
nonnegative), so it lies below its endpoint chord. Conversely
test functions of one component. The proof also works with
independent pins by retaining the pin-only spaces. In particular
any number of identical independent boxes has exactly the
same cost on every mesh. If different components take turns
dominating, sum the **interval maxima**. A single shared gauge
constraint across components can enlarge the invariant algebra
beyond the tensor product. The next calculation treats such a case.

## 3. A common worst direction for transverse Gaussian modes

For each spatial mode take three independent color copies of
a centered scalar pair $(X_i,Y_i)$ with correlation
$r_i=e^{-\omega_i}\in(0,1)$ and stationary variance
$v_i=r_i/(1-r_i^2)$. Observe $\sqrt s(X+Y)+N$ for unit Gaussian
noise. Restrict inputs to invariants of **one common** $SO(3)$
rotation. These are the scaled coordinates of the open-box
calculation below. Set $r_*=\max_i r_i$.

For a scalar coordinate the normalized Hermite polynomials of
degree $m$ have $K_s$ eigenvalue $k_i(s)^m$, where
$$
 k_i(s)=\frac{s r_i(1+r_i)}{1-r_i+2sr_i}.
$$
Indeed $k_i$ is the squared correlation of $X_i$ and its
observation. Gaussian conditional expectation takes normalized
Hermites into normalized Hermites times powers of that correlation
by the exponential generating function. The independent
coordinates give the product rule. No linear term survives the
common rotation.

**Claim.** The largest rate at every $0<s<1$ is attained by
$|\mathbf X_*|^2-3v_*$ on a slowest mode. In particular every
mesh gives
$$
 d(s,u)=\log\frac{1-k_*(s)^2}{1-k_*(u)^2},\qquad
 D_\pi=-\log(1-r_*^2).                                       \tag{3}
$$
To prove the claim, list the factors of a Hermite eigenvalue
with repetition, $k_1,\ldots,k_m$, $m\ge2$. Its logarithmic
residual rate is
$$
 \frac{(\prod k_i)'}{1-\prod k_i}
   =\frac{\sum_i a_i h_i}{\prod_i(1+a_i)-1},\quad
 a_i=\frac{1-k_i}{k_i},\quad
 h_i=\frac{k_i'}{1-k_i}
     =\frac{r_i(1+r_i)}{(1-r_i+2sr_i)(1+sr_i)} .
$$
Both $k_i$ and $h_i$ increase with $r_i$ by direct
differentiation. Replace every $h_i$ by $h_*$. Since
$a_i\ge a_*$, the pair terms alone in the denominator contribute
at least $(m-1)a_*\sum_i a_i/2$. Hence the expression is at most
$h_* /(1+a_*/2)$, with equality for two copies of a slowest
coordinate. The rotationally invariant quadratic above attains
this equality. Integrate on any interval and use positivity of
the diagonal forms to include arbitrary invariant inputs. The
limits at zero follow by continuity.

This check includes soft modes. As $\omega_*\to0$,
$D_\pi=\log(1/(2\omega_*))+o(1)$. In particular a frequency
$a\omega$ per step gives $e^{-D_\pi}/a\to2\omega$, allowing
the contraction to vanish as the physical frequency goes to zero.
Most of the divergent cost is encountered at small normalized
precisions. For $s\gg\omega_*$ and $s\ll1$ the limiting
logarithmic rate has leading size $1/s$, by (3). For every
fixed $s>0$ the cost **remaining** from $s$ to 1 stays bounded.

## 4. All fixed subintervals for the interacting Wilson law

**Proposition.** In the stationary isotropic $SU(2)$ open spatial
box of [open-box.md](open-box.md), fix the side $n$. Normalize
precision as above and retain the full physical input. As
$\beta\to\infty$, the interval costs converge uniformly for
$0\le s\le u\le1$ to (3) with $r_*=e^{-\omega_n}$. In
particular the extra cost of allowing a different worst direction
on each interval vanishes on any fixed finite partition.
Section 5 removes the restriction on the number of intervals.
The box size remains fixed. The proof needs operator convergence, since weak convergence
of a finite set of observables would miss escaping modes.

**Common coordinates.** Use the tree, Haar transport, rooted
temporal variables and transverse projection $P_\perp$ of
open-box.md. In this section $X,Y,H$ denote the scaled Lie
algebra coordinates of (3) there. Lowercase $x,y$ are the
corresponding tree-fixed group links. Let $A=P_\perp X$ and
$B=P_\perp Y$ (here $B$ is a coordinate, distinct from $B_s$).
They are bijective linear coordinates on the tree-zero slices.
The density on $X,Y,H$ of the stationary pair in rooted variables
converges in total variation to the density proportional to
$$
             \psi_0(X)\psi_0(Y)e^{-Q(X,Y,H)},                 \tag{4}
$$
where $\psi_0$ is the normalized Gaussian ground vector in
Lebesgue coordinates. Indeed in the rescaled kernel integrand
of open-box.md insert the two normalized ground vectors and
divide by the top eigenvalue. The vectors converge in $L^2$ by
operator convergence and simplicity. The errors from inserting
their limits are bounded by Cauchy–Schwarz and the bounded
operator norms of the positive kernels, taking absolute values
of each vector difference. With fixed vectors the integrand
converges by the global Gaussian domination in (5) there. In
$A,B$ the paired law after integrating $H$ is exactly §3 by
the Mehler formula, with off-diagonal precision $-1$.

**Observation and gauge.** For $s>0$, equivalently observe
$\sqrt{\beta s}(x+y^h)+N$, with independent standard real
quaternion noise on each link and $y^h_e=h_u y_e h_w^{-1}$.
This expression is in the first slice's tree frame. The physical
posterior prediction on an invariant input is unchanged if the
observation is transformed by any simultaneous vertex gauge,
since the full law is invariant and the noise is orthogonal.
Consequently it suffices to keep the link lengths and the
tree-fixed unit parts of the observed quaternions, modulo common
conjugation. Zero lengths are null. The change of frame can be
made after sampling the pair, because the rotated independent
noise has the same conditional law. Absorb the root of the
relative gauge into the second tree slice as in open-box.md.
The resulting joint law is still invariant under a common
conjugation. Omitting the final conjugation quotient from the
readings therefore leaves predictions of invariant inputs
unchanged. The conditional expectation given these readings
is invariant by equivariance.

Subtract $2\sqrt{\beta s}$ from each observed length. Take
principal logarithms of the tree-fixed unit parts, multiply by
$2\sqrt{\beta s}$ and apply $P_\perp$. For fixed $s>0$ these
readings converge jointly with $X$ **in total variation** to
$$
          \big(N_{\rm real},\ \sqrt s(A+B)+P_\perp N_{\rm imag}\big)
                                                               \tag{5}
$$
with the input distributed by (4). The real coordinates convey
no limiting information. To see this, expand the unit part of
each quaternion at the positive scalar direction. Before tree
fixing, the scaled imaginary increment tends to
$\sqrt s(X+Y-d_0H)+N_{\rm imag}$. Tree fixing adds a gradient
to first order, and $P_\perp$ removes both gradients. The
expansions hold in $C^1$ on each compact set of scaled
coordinates and noise. Total variation follows by appending
the unused gradient part $(1-P_\perp)N_{\rm imag}$ and keeping
$X,Y,H$. For fixed $X,Y,H$ the limit map in the noise is an
affine isometry in orthogonal coordinates. On any fixed ball,
after composing with its inverse the maps converge in $C^1$
to identity, hence are injective there for large $\beta$.
The change of variables for a smooth compactly supported noise
density inside the ball gives $L^1$ convergence of densities
(the inverse converges on interior compact sets). Approximate
the Gaussian by such densities, integrate in the latent variables
by domination, and use total variation of (4) to change the
input law first. Finally discard unused coordinates. The
order here fixes $s$ before expanding.

**From joint laws to operator bounds.** Include constants first.
Transport $K_s$ to the invariant Lebesgue space by multiplying
inputs by the normalized rescaled ground vector $\psi_\beta$,
extending the operator by zero outside the chart. For a bounded
invariant input $f(X)$, the prediction norm squared is the
supremum over bounded measurable $g$ of
$E[2f g-g^2]$, with $g$ a function of the readings bounded by
$\|f\|_\infty$. Thus the total variation convergence above
gives convergence of these quadratic forms. Since
$f\psi_\beta\to f\psi_0$ in $L^2$ and $f\psi_0$ range over a
dense set, this gives weak operator convergence by polarization
and the contraction bound. At $s=0$ use the rank-one projection.

On this common space $0\le K_s\le K_1$ and $K_1$ converges
in norm to a compact positive operator by open-box.md and
the stationary endpoint identity. This improves weak to norm
convergence. For a finite-rank spectral projection $E$ capturing
all but $\epsilon$ of the limiting endpoint in operator norm,
the $(1-E)$ diagonal block of $K_s$ has norm at most
$\epsilon+o(1)$ and the off-diagonal blocks at most its square
root by positivity. On $E$ use finite dimensionality.
Convergence is uniform in $s$ by monotonicity, sandwiching
between points of a fixed fine mesh. The limiting family is
norm continuous by the Hermite formula and compact endpoint
domination. Subtract the ground projections to center the
operators. On the padded directions their residual forms are the
identity, which does not affect the supremum in (1).
The centered limiting residuals are bounded below by
$1-r_*^2>0$ for fixed $n$, so the generalized quotients and
their logarithms converge uniformly. This proves the proposition. Uniform approximation of individual
intervals alone leaves open the cost of arbitrarily many intervals.

## 5. No hidden adaptive cost at arbitrarily fine precision

**Strengthening for each fixed box.** Write $D_\beta(s)$ for
the positive derivative form $K'_s$ in the common space of §4,
and use a subscript $\infty$ for the Gaussian limit. Then
$$
 \int_0^1\|D_\beta(s)-D_\infty(s)\|_1\,ds\ \longrightarrow 0,
 \qquad \int_0^1 C_\beta(s)\,ds\ \longrightarrow
                          -\log(1-e^{-2\omega_n}).             \tag{6}
$$
Here $\|\cdot\|_1$ is trace norm. Consequently the excess of
(1) over its single-interval value vanishes **uniformly over
all finite partitions**, even if selected at each cutoff. The
following steps rule out loss into a narrow precision range
or into modes escaping every finite truncation.

**Total derivative mass.** The uncentered endpoints $K_1$ have
convergent traces, not just operator norms. On the rooted
Lebesgue chart the rescaled transfer has continuous kernel
before extension, with the Haar square-root factors vanishing
on the boundary. Projection onto physical states averages over
a common root rotation on one argument. By the positive-kernel
trace formula (Mercer on the compact chart closure), its trace
is the integral of this projected diagonal. The kernel evaluated
at $(X,gX)$ before integrating $H$ is bounded by
$\exp[-c_n(|X|^2+|H|^2)]$ by (5) of open-box.md, uniformly in
the rotation $g$. Dominated convergence applies, including the
compact rotation average, and the normalizing top eigenvalue
converges to a positive number. The Gaussian trace formula also
follows by exhausting with compact coordinate sets, using
positivity and monotone convergence of the compressed traces.
The initial projection has trace one. Thus
$$
 \int_0^1\operatorname{Tr}D_\beta(s)\,ds
     =\operatorname{Tr} K_1-1
        \longrightarrow \int_0^1\operatorname{Tr}D_\infty(s)\,ds .
$$
Use the martingale identity for each basis element and Tonelli.
For finite cutoff the derivative form (2) is bounded at fixed
$\beta$ by boundedness of the signal. For the Gaussian use the
Hermite formula, or the same filtering identity by truncation
for bounded inputs. The trace identity gives trace class almost
everywhere. Centering subtracts a constant projection with zero
derivative.

**Pointwise derivative on test inputs.** For a bounded invariant
$f$ put $F_\beta(s)=\langle f\psi_\beta,K_s f\psi_\beta\rangle$
using uncentered operators. This converges pointwise by §4.
There is a useful curvature bound for this scalar function which
requires no control of the size of the latent signal.

Use the equivalent observation $A+N/\sqrt s$, where
$A=\sqrt\beta(x+y)$ in the full link frame and the noise has
dimension $d$. Write $p$ for its density and $h$ for the same
density weighted by $f$. Put $g=h/p$. Then $|g|\le\|f\|_\infty$,
$F_\beta=\int h^2/p$, and primes denoting $s$ derivatives give
$$
 F_\beta''=\int\left(2g h''-g^2p''+
                        2(h'-gp')^2/p\right).
$$
For the kernel from a fixed latent point, its log derivative
at a sample is $J=(d-|N|^2)/(2s)$, and the second derivative
divided by the kernel is $J^2-d/(2s^2)$. Hence
$\int|p''|\le d/s^2$ and $\int|h''|\le\|f\|_\infty d/s^2$
by Gaussian moments. For the last term use conditional Jensen
on $E[(f-g)J\mid A+N/\sqrt s]$. This yields
$|F_\beta''|\le 7d\|f\|_\infty^2/s^2$.
Differentiation under the integral on compact interior precision
intervals is justified at each finite cutoff by bounded signal
support and Gaussian tails. The bound itself is independent of
the cutoff for fixed graph.

At each $0<s<1$ use a difference quotient and then shrink its
step. The uniform curvature bound and differentiability of the
Hermite limit prove
$\langle f\psi_\beta,D_\beta(s) f\psi_\beta\rangle\to
\langle f\psi_0,D_\infty(s) f\psi_0\rangle$. No bound on the
curvature near zero is needed.

**Upgrade to the full space.** These nonnegative scalar
derivatives have convergent integrals by the two endpoint
forms. They converge in $L^1(ds)$ by the nonnegative density
lemma (integrate their minima). We can replace $f\psi_\beta$
by $f\psi_0$: integrated Cauchy–Schwarz and
$\int D_\beta=K_1-K_0\le I$ bound the error by the norm of the
vector difference times the sum of their norms. Polarization
and density give convergence in integrated trace norm on
every fixed finite-rank compression. Take a projection $E$
capturing all but $\epsilon$ of the integrated limiting trace.
By total trace convergence the integrated complementary diagonal
trace is at most $\epsilon+o(1)$. For each positive derivative
the trace norm of the off-diagonal block is bounded by the
geometric mean of the two diagonal traces, by factoring through
the square root. Integrate and apply Cauchy–Schwarz. This proves
the first part of (6).

Finally $C_\beta(s)$ is the norm of
$B_s^{-1/2}D_\beta(s)B_s^{-1/2}$ with centered $K_s$, padding the
constant and the missing chart by identity in $B_s$. Uniform
norm convergence and the positive lower bound of §4 give uniform
convergence of the inverse square roots. The first part of (6)
and the integrated trace bound now give the second part by (3).

**Limit of the argument.** The trace and inverse-residual bounds
are volume dependent. Taking $n$ large *after* weak coupling
gives cost asymptotic to $\log n$ up to an additive constant,
as in a massless control. Equation (6) does not control the
physical scaling trajectory.

## 6. A scale-by-scale diagnostic

There is a simple way to distinguish two failures of the desired
near loss. Put $s_0=a$ in fixed physical units, $0<a<1$. Seek
bounds independent of the cutoff and volume on
$$
 d(0,a),\qquad
 \int_a^1 [sC(s)-1]_+\,d\log s .                              \tag{7}
$$
Use one interval at the beginning and the rate comparison
thereafter. Bounds $M_0,M_1$ give
$d(0,1)\le M_0+\log(1/a)+M_1$. Thus the variance lost on a
step is at least $a e^{-M_0-M_1}$. It suffices to get such
bounds on a positive fraction of steps in each physical stride.
These tests are sufficient only. A large positive excursion can
be compensated by small rates elsewhere, which (7) ignores.

* **Early information.** For §3,
  $s h_i\le1$ since the denominator minus the numerator of
  $s h_i$ is $(1-r_i)(1+2sr_i)+2s^2r_i^2$. Hence the second
  quantity vanishes even in arbitrarily soft Gaussian controls.
  For $\omega_*=a\omega$, $k_*(a)\to2/(2+\omega)$ and the
  first quantity diverges as the physical frequency goes to
  zero. The measurement already resolves the soft mode at
  very low precision.
* **Late excess.** Take instead a two-state stationary pair
  $X,Y=\pm1$ with joint density proportional to $e^{\beta XY}$.
  Only one centered direction exists. At $t=\beta$ the posterior
  conditional variance of $X$ is $\operatorname{sech}^2 z$, and
  the observation law is the centered Gaussian of variance
  $\beta$ tilted by $\cosh^2 z$. Independence gives
  $C(1)=\beta E_{G\sim N(0,\beta)}\operatorname{sech}^2 G
          \sim\sqrt{2\beta/\pi}$.
  In fact $d(0,1)=-\log(1-\tanh\beta)\sim2\beta$. Choose
  $a=1/\beta$ for this control. At $t=1$ the residual is bounded
  below uniformly for large $\beta$, since the prior tends to
  $X=Y$ uniform on the two diagonal points and both drifted
  Gaussian densities overlap. Thus $d(0,a)=O(1)$ while the
  second quantity diverges by the bound above. A universal
  claim $sC(s)\le1$ would fail even for this elementary pair.

Neither separation test in (7) is proved for physical Wilson
volumes. One useful next target is a bound on the earliest
measurement's maximal correlation with gauge-invariant inputs.
A late-precision measurement alone cannot detect the first
failure.

## 7. Full-path experiment with a trace field

[check_flow.py](check_flow.py) computes the whole path in the
stationary one-link rotor of [observation.md](observation.md).
Its electric coupling is $\beta$, and its independent trace
field is $\gamma$ with $M(x)=\exp(\gamma(x-1)/2)$ for scalar
part $x$. It is a control with a class-function potential,
not a four-dimensional Wilson lattice simulation.

All entries below are dimensionless integrated costs. The first
two columns of results use **only the trace input**. The
projected column integrates $E[\chi\operatorname{Var}_t f]/
E\operatorname{Var}_t f$ in unscaled precision for that input.
The last two columns compare the largest generalized eigenvalue
integrated over precision against optimizing a single input at
the end. There is no general ordering between the projected and
adaptive columns.

| $\beta$ | $\gamma$ | Trace | Projected | Adaptive | Best single input |
|---:|---:|---:|---:|---:|---:|
| 8 | 8 | .170526 | .174642 | .170554 | .170533 |
| 16 | 0 | 2.383956 | 2.394074 | 2.383956 | 2.383956 |
| 16 | .0625 | 2.246944 | 2.258777 | 2.266835 | 2.264552 |
| 16 | .25 | 1.652078 | 1.671900 | 1.684319 | 1.678804 |
| 16 | 1 | .990881 | 1.013623 | .995133 | .994499 |
| 16 | 4 | .484078 | .498542 | .484433 | .484356 |
| 16 | 16 | .163849 | .168205 | .163856 | .163850 |

In this sweep the largest relative excess of the adaptive cost
over the single-input cost was about 0.33%, at $\gamma=.25$.
There the change of maximizing input is detectable. The result
does not justify treating these two costs as identical. For
example the corresponding lower bounds on the residual fraction
are $e^{-1.684319}$ versus $e^{-1.678804}$. No extrapolation
to larger graphs is intended.

The response per log precision $sC(s)$ also changes shape.

| $s$ at $\beta=16$ | $\gamma=0$ | $\gamma=.25$ | $\gamma=16$ |
|---:|---:|---:|---:|
| 1/128 | .10200 | .03674 | .00027 |
| 1/32 | .32024 | .15848 | .00189 |
| 1/8 | .65180 | .46278 | .01634 |
| 1/4 | .69565 | .56814 | .04422 |
| 1/2 | .62278 | .55695 | .09458 |
| 1 | .48345 | .45626 | .15593 |

**Reproduction.** Compute the positive transfer eigenvector by
power iteration at Gauss–Chebyshev nodes for the class measure.
For the two scalar parts $x,y$ write $p=\sqrt{1-x^2}$,
$q=\sqrt{1-y^2}$, $z=(z_0,\mathbf z)$, $\rho=|\mathbf z|$,
and $b=\beta-t$. Given cosine $u$ of the first imaginary axis
against the field, integrate the second axis explicitly. Up to
constants the observation-dependent weight in (1) of
observation.md, before multiplying by both exterior densities, is
$$
 e^{z_0(x+y)+bxy}
 \int_{-1}^1 e^{\rho p u}\frac{\sinh(qL)}{qL}\,\frac{du}{2},
 \qquad L^2=\rho^2+b^2p^2+2\rho bpu .
$$
Derivatives in $z_0,\rho$ supply both conditional mean components
of $S$ given $x$ and the observation. The remaining two vanish
by axial symmetry. Center these means in the conditional class
law, take their two Gram matrices in prior-orthonormal
coordinates and average over observations. This gives the
numerator matrix of (2). The denominator uses the posterior
probability Gram matrix subtracted from identity, with the
constant direction padded. The observation law includes the
Gaussian drift factor and the radial Jacobian. Integrate time
in $\log(1+t)$.

The checks independently compare $K_1$ to the transfer, the
integral of the derivative matrix to $K_1-K_0$, the trace-input
cost to the exact endpoint quotient, and two resolutions
(class, observation per coordinate, angle, precision) of
$(32,76,32,26)$ and $(36,100,36,32)$. Observation ranges extend
nine standard deviations beyond possible mean coordinates.
These are floating-point quadratures and finite class
discretizations, without certified enclosures for the errors
or for the omitted class functions.
