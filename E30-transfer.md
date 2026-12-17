# E30. From a Euclidean variance bound to a physical transfer gap

[Independent proposal](https://github.com/nihilist-narwhal/yang-mills/blob/2f1a29138c4822d578e8b595322b04e57a6995b8/independent/01-phase1-diagnosis.md) · [Gauge curvature](E29-ward.md) · [Gaussian interface](observation.md) · [Window](window.md)

A Wilson transfer step is an integral kernel. Its Dirichlet form
is a mean squared jump, generally different from a metric gradient
form on the spatial vacuum. Here is a way to use curvature on the
**space-time** lattice instead. It preserves the square root needed
to convert a diffusive estimate to an energy.

**Theorem.** Use the radius-two metric of E29 and isotropic Wilson
SU(2) with $\beta>0$ in four Euclidean dimensions on a fixed finite
periodic spatial lattice. Suppose the Euclidean Poincaré constant
on gauge-invariant functions has lower limit at least $\kappa>0$
as periodic time tends to infinity. For every positive nonvacuum
physical transfer eigenvalue ratio $r=e^{-m}$,
$$
 \boxed{\qquad \kappa\le 6\beta\sinh^2(m/2),\qquad
 m\ge 2\operatorname{arsinh}\sqrt{\kappa/(6\beta)}.\qquad}       \tag{1}
$$
The bound also works with just the additive test functions in §2.
It holds simultaneously over all electric flux sectors. Combining
with E29 gives a lattice lower gap bound uniform over all spatial
periods at least three for
$\beta<3/[4(2+\sqrt6)]$, using $\kappa=3/4-(2+\sqrt6)\beta$.

## 1. Smooth one eigenfunction across a random interface

First take the infinite-time stationary vacuum path measure on this
fixed spatial lattice. Write $X,Y$ for neighboring spatial slices
with the second transported by temporal links to the first frame.
Their lifted joint density relative to Haar is proportional to
$$
 l(X)l(Y)\exp(\beta X\cdot Y)
$$
with the same gauge-invariant $l$ at both ends, the product of the
ground vector and magnetic half-weight. Indeed temporal links
integrate out by changing the frame of the second slice. Inner
products here use unit quaternion coordinates. On orbits the
successive slices form a reversible Markov chain with normalized
physical transfer eigenvalues. Conditional on these orbits the
step variables can be generated independently on distinct steps
for gauge-invariant pair readings. This follows by choosing arbitrary
slice representatives and sampling the temporal links from their
one-step conditional densities, independently along time. The
expectation of an invariant reading does not depend on the
representatives.

Take a normalized centered real orbit eigenfunction $f$ of ratio
$r\in(0,1)$, bounded by continuity of the kernel and strict
positivity of the ground vector on the compact lattice. Put
$S=X+Y$, $O=\sqrt\beta S+N$ for independent standard Gaussian
$N$, $h(O)=E[f(X)\mid O]$, and $H(S)=E_N h(\sqrt\beta S+N)$.
The likelihood cancels $\beta X\cdot Y$ exactly, leaving identical
independent endpoint posteriors. Simultaneous vertex rotations
preserve $h,H$. In particular $H$ is a physical function of the
two slices and the intervening temporal links. We have
$$
 E h^2=E f(X)f(Y)=r,\qquad
 E[H\mid X]=r f(X),\qquad E[H\mid Y]=r f(Y).
$$
For example $E[h\mid X]=E[f(Y)\mid X]$ by the posterior
factorization, and the lift gives the orbit transition on $f$.
Projecting onto $f(X)+f(Y)$ gives the useful two-sided budget
$$
 v=E H^2\ge \frac{2r^2}{1+r},\qquad
 E\operatorname{Var}_N h=r-v\le\frac{r(1-r)}{1+r}.             \tag{2}
$$
By Gaussian differentiation and projection onto the linear
coordinates of $N$,
$E|\nabla_S H|^2\le\beta(r-v)$.

## 2. Add along time before applying Poincaré

Use the same function $H$ at each step and $F_n=\sum_{j=0}^{n-1}H_j$.
For $k\ge1$, conditioning on the intervening slice orbits gives
$E H_0H_k=r^{k+1}$, including $k=1$. Hence
$$
 \lim_{n\to\infty}n^{-1}\operatorname{Var}F_n
 =v+2r^2/(1-r)\ge 4r^2/(1-r^2).                               \tag{3}
$$
Each output link of the list $(S_j)$ is a spatial link plus a
three-link transport. Each of the four partial derivatives has
operator norm $1/2$ from the E29 metric to ambient quaternion
coordinates. Each spatial input occurs at most twice and each
temporal input at most six times. Row Cauchy–Schwarz therefore
bounds the squared differential norm of the whole list by six.
Consequently
$$
 E|\nabla F_n|^2\le6 n\beta(r-v).                               \tag{4}
$$
For each fixed $n$ the smooth cylinder test and its gradient square
pass from a periodic time circle to the vacuum path law as its
length tends to infinity. This uses the simple positive transfer
top at **fixed spatial volume and coupling**, with no uniform
mixing assumption. Apply the assumed variance bound first, then
send $n$ to infinity. Equations (2)–(4) give
$\kappa\le(3/2)\beta(1-r)^2/r$, proving (1).

## 3. What a multiscale argument needs to preserve

In lattice units a lower bound of order $\beta a^2$ on this
Euclidean Poincaré constant would suffice for a positive lower
transfer gap in physical units at lattice spacing $a$. It would
even suffice to prove the variance inequality only on time sums
of Gaussian-smoothed, gauge-invariant two-slice functions as above.
No control on all stochastic modes is logically necessary for (1).
The lattice-to-continuum construction, identification, and limits
are separate.

Conversely the [winding estimate](E26-barrier.md) makes any full
Euclidean invariant Poincaré constant in that small-box region at
most $C\beta\exp(-c\sqrt{\beta/L^3})$ in the infinite-time limit.
This is why an ultraviolet positive quotient contribution by itself
cannot certify all scales. The size dependence has to appear in
the hypothesis. In particular one cannot substitute the curvature
of a spatial three-dimensional Wilson law for the four-dimensional
bound in (1).
