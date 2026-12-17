# E32. A conditional variance test that tolerates rare endpoints

[Three-step bridge](E31-bridge.md) · [Checks](check_ward.py) · [Earlier replica test](replica.md)

The uniform bridge test can charge a corridor that only exceptionally
chosen ends force. The following alternative averages **before**
taking the operator norm. It still tensorizes exactly. Its cost is
that the stationary vacuum now enters the average.

Let $P$ be the stationary reversible orbit transition over $s$ time
steps, with invariant probability $\pi$, nonnegative spectrum and
largest centered eigenvalue $r=e^{-sm}<1$. Draw three successive
states $A,X,Y$. Conditional on $A=a$, write $\mu_a=P(a,\cdot)$,
$\nu_a=P^2(a,\cdot)$. Define
$$
 R_a:L^2(\nu_a)\to L^2(\mu_a),\quad R_af(x)=P f(x),
 \qquad M_a=R_a^*R_a,\qquad \Pi_a f=\nu_a f .
$$
$M_a$ is a positive contraction preserving constants. It redraws
$X$ given $a,Y$, then draws a new $Y$ given $X$. For $k\ge1$ put
$$
 c_k=\sup_f\frac{\int\langle f,(M_a^k-\Pi_a)f\rangle_{\nu_a}\,\pi(da)}
                  {\int\operatorname{Var}_{\nu_a} f\,\pi(da)} .
$$
Use one common $f$ with positive denominator. The centered numerator
is also the covariance across $k$ such redraws, averaged over $A$.

**Result.** If $c_k^{1/k}\le t<1/2$, then
$$
                 m\ge \frac1{2s}\log\frac{1-t}{t}.            \tag{1}
$$
For independent products at the same stride,
$c_k(\bigotimes_i P_i)=\max_i c_k(P_i)$ for every finite number
of factors. No rank, number of modes, or volume appears in (1).

## 1. What is exact and what is a relaxation

The denominator is $\|f\|_\pi^2-\|P^2 f\|_\pi^2$. At $k=1$ the
numerator is $\|Pf\|_\pi^2-\|P^2 f\|_\pi^2$, so by the spectral
theorem $c_1=r^2/(1+r^2)$. This case just restates the gap.
On centered fibers the quotients for a fixed $f$ are moments of
a probability law on $[0,1]$, by spectral calculus with the fiber
squared lengths as mixing weights. Thus $c_k^{1/k}$ is nondecreasing
and (1) follows. For $k>1$ this is a stronger input, usable if
conditional redraws are easier to bound. One should not infer
new gap information merely from taking powers.

At $k=2$ the numerator has the concrete form
$$
 E\big[( E[P f(X)\mid A,Y]-P^2 f(A))^2\big].
$$
Given $A,Y$ the law of $X$ is the midpoint bridge proportional to
$K(A,x)K(x,Y)$ for $K=T^s$ relative to the original slice measure.
All ground factors in this conditional law cancel. The outer
distribution and $P f$ still require the vacuum, obtainable as
long-period limits at fixed cutoff. For any $k$, replacing the
fiber operator by its largest centered eigenvalue before averaging
can lose the result.

## 2. Tensorization proof

Condition on all starting points $a_i$. On the product endpoint
space let $\Pi_i$ mean averaging just variable $i$ under its
$\nu_{a_i}$. The mutually orthogonal components
$$
 g_i=(I-\Pi_i)\prod_{j>i}\Pi_j f
$$
sum to $f$ minus its conditional mean. Each component subspace
is preserved by $\bigotimes M_{a_i}$. On it the $k$th power is
bounded in positive operator order by $M_{a_i}^k$ acting on
coordinate $i$ alone, since all other factors are positive
contractions. For fixed other starting points and other endpoint
coordinates, $g_i$ is the centering in $i$ of a function independent
of $a_i$. This is why the **averaged** one-coordinate bound applies.
Integrate in $a_i$ first, then over the other variables. Sum the
orthogonal squared lengths to get the upper bound. Testing a function
of one coordinate gives the reverse inequality.

## 3. Exact adversarial check

Take the length-three two-corridor graph from E31, numbered around
the six-cycle from bottom 0 to top 3 and back. Downhill transition
probability per edge is $2/5$, uphill $1/25$, the rest is holding.
Mix in an independent stationary refresh with probability $10^{-6}$.
The invariant weights are proportional to $10^{-\mathrm{height}}$.

[The script](check_ward.py) verifies using rational elimination that
the kernel is strictly positive definite in stationary coordinates,
the two interior corridor signs conditioned on endpoints $3,0$
have correlation above $0.99$, yet
$$
                         c_2<(9/25)^2 .
$$
Thus (1) certifies $m\ge\log(4/3)$ at stride one on every finite
product of these chains. The sufficient condition in E31 fails
already on one factor. For comparison the worst squared one-sided
correlation at the top exceeds $0.8$ as well. This calculation
shows a genuine difference between the criteria in a control.
It does not say the averaged test passes on every biased corridor
as the length grows.

**Open Wilson question.** Can a bound on the averaged covariance
of two conditional redraws beat one quarter of the endpoint
conditional variance at a bounded physical stride, uniformly in
the cutoff and the needed volumes? A scalar test on a few loops
only supplies a lower bound for $c_2$. An upper bound needs a
quadratic form inequality on all endpoint functions. The result
removes the independent-product penalty, but interacting blocks
need not tensorize.
