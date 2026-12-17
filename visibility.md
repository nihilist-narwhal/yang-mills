# A sufficient infrared test with a polynomial target

**Conditional reduction, no mass-gap claim.** This combines the
idea of retaining the same readings through a cut with a
low-energy estimate already in the 15 November manuscript
[*Continuum Yang–Mills theory*, §46, printed pp. 390–391](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf).
The only new requirement below is an **open** lower bound on a
sum of squared matrix elements. It may be stronger than a gap.
The proof here is elementary spectral analysis, independent of
Huang's Ising claims. No novelty claim is intended.

## 1. Use time, keep every channel, remove the whole vacuum

Fix one nontrivial reconstructed theory in three space dimensions,
with positive Hamiltonian $H$ and commuting spatial translations
$U(x)$. Time and length are in a fixed physical unit. Take compact
smooth word vectors $u_i=A_i\Omega$ with dense linear span. The
construction uses all gauge-invariant field labels and products.
Take a countable dense choice in their test topologies. Assume
$$
 \langle u_i,1_{(0,E]}(H)u_i\rangle\le C_i E^2,\qquad 0<E\le1 .
                                                               \tag{1}
$$
This is the form of (46.4) in the informal submission. To see the
mechanism, the time derivative of a vacuum commutator at equal
time is spatially compactly supported by locality of the smeared
words. Its Fourier transform bounds the positive measure weighted
by energy (also a positive reflected term for the adjoint).
The forward cone puts shell $[E/2,E]$ in a spatial momentum ball
of volume $O(E^3)$. Divide by $E/2$ and sum shells. This argument
controls positive energies arbitrarily close to zero. It does
not exclude them.

Set $v_i=(1-e^{-H})u_i$. Their span is dense in $(\ker H)^\perp$
by the kernel-range identity. Choose fixed positive weights with
$\sum_i w_i(C_i+\|u_i\|^2)<\infty$, for example
$w_i=2^{-i}/(1+C_i+\|u_i\|^2)$ for $i\ge1$.
Define
$$
 D(t)=\sum_i w_i\|e^{-tH/2}v_i\|^2 .
$$
It is positive, decreasing and $D(t)\le C t^{-4}$ for $t\ge1$.
Indeed the filter contributes two extra powers of $E$ to the
low-energy measure. The weighted cumulative mass is bounded by
$C'E^4$ also above one by finite total mass. Integrate against
$t e^{-tE}\,dE$. In terms of heat correlators the filter takes
the second difference at $t,t+1,t+2$. There is no subtraction of
a guessed vacuum expectation or assumption that a mixed law
clusters.

## 2. The open comparison

For dyadic $t=2^k$ define
$$
 B(t)=\int_{|x|\le t}\sum_{i,j}w_iw_j
 |\langle v_j,U(x)e^{-tH}v_i\rangle|^2\,d^3x,\qquad
 V(t)=B(t)/D(2t).
$$
This measures how well a translated family of fixed probes sees
the propagated vectors. It is not a probability. One can even use
a fixed finite subfamily in the **numerator**, retaining the full
denominator. The sufficient condition is
$$
                      t V(t)\longrightarrow\infty.            \tag{2}
$$
In particular $V(t)\ge c t^{-1+\epsilon}$ eventually suffices.
It is essential to prove a lower bound. Locality alone supplied
an upper bound in (1).

**Proof.** Split time evenly and use Cauchy–Schwarz before
integrating over the ball. With $b=4\pi/3$,
$$
 B(t)\le b t^3 D(t)^2,\qquad
 F(2t)\le\frac{16b}{t V(t)}F(t)^2,\quad F(t)=t^4 D(t).
$$
As $F\le C$, (2) gives $F(2t)/(2C)\le[F(t)/(2C)]^2$ from
some dyadic $t_0$ onward. Iterating gives $D(t)\le C'e^{-mt}$
for some $m>0$ by monotonicity between these times.
Positive weights imply each $v_i$ has no spectral mass below
$m$, by testing $[0,m']$ for each $m'<m$. Density gives the
gap on the full positive-energy space. Nontriviality of that
space is separate. This proof also works under the weaker
eventual bound $tV(t)\ge32bC$ with a valid $C$.

**A useful simplification.** Proving
$D(2t)\le Kt^{4-\epsilon}D(t)^2$ directly also suffices.
The reading formulation localizes the potential lower-bound
witnesses. Neither estimate is known here for Yang–Mills.

In a single phase these tests concern that phase. Alternatively
use the integrated spectral measures of a phase decomposition,
with common summable bounds, and compute $B$ with the averaged
matrix elements. The same argument gives a uniform gap for almost
every phase by positivity, countability and density in each phase.
If every finite-time diagonal correlator is continuous on a
full-support character space as in §46, the inequalities
$\langle v_i,e^{-tH}v_i\rangle\le e^{-mt}\|v_i\|^2$
extend to every character by continuity. This does not identify
different infinite-volume limits. One still has to verify the
construction, test class and physical normalization for every
required group. No lattice-first exchange of limits is used.

## 3. Is the factor of time real?

In a one-particle scalar channel take $E(p)=\sqrt{|p|^2+m^2}$
and the word spectral weight $e^{-|p|^2}d^3p/(2E(p))$.
This is a benchmark for the test, not a candidate gauge model.
The filtered radial measure entering $D$ is
$$
 d\mu(p)=e^{-|p|^2}(1-e^{-E(p)})^2\,d^3p/(2E(p)).
$$
The numerator integrates the squared spatial Fourier transform of
$e^{-tE}\mu$ on a ball of radius $t$, without Fourier prefactors.

* **Massless.** Rescale $p=k/t$. Then $D(t)\asymp t^{-4}$
  and the transform at $x=ty$ is $t^{-4}$ times a function
  converging uniformly for $|y|\le1$ to a continuous function
  nonzero at zero. Hence $V(t)\asymp t^{-1}$. A lower bound
  $V(t)\gtrsim1/t$ with no constant control would be insufficient.
* **Massive pole.** Rescale $p=k/\sqrt t$. Then
  $D(t)\asymp e^{-mt}t^{-3/2}$. After rescaling, the Fourier
  profile converges in $L^2$ by Gaussian asymptotics near zero
  and exponential tails. The ball in the rescaled spatial
  coordinate grows as $\sqrt t$, so $V(t)$ tends to a positive
  constant.
* **Caution about continua.** Add an independent spectral
  coordinate $s\in[0,1]$ of density $2s\,ds$ and use mass
  $m+s$ with $m>0$ in the same single probe. The additional
  integral supplies $t^{-2}$ to each amplitude by Laplace
  scaling, so $V(t)\asymp t^{-2}$ even though this channel is
  gapped. This warns against treating the sufficient condition
  as necessary or assuming a lowest stable particle.

[The script](check_visibility.py) checks the first two scalings
by radial quadrature. A single-probe benchmark cannot establish
a gap in a full interacting theory. A lighter decoupled sector
would go entirely undetected by such a test if the denominator
were truncated too.

## 4. What a transfer argument would have to supply

A useful analogue of Huang's finite readings would show that
for the evolved **whole family**, the sum of observed squared
overlaps in a physical ball is at least $t^{-1+\epsilon}$ times
its propagated squared norm, with weights fixed before time
grows. Approximating each field separately with fixed absolute
error does not give this. The denominator may be exponentially
small. Nor does conditional independence given a full separator
imply the inequality. A free massless scalar already has spatial
Markov structure. The central issue is how much of the surviving
low-energy signal the fixed local readings see.

## 5. Quantifiers matter

An observation from internal review clarifies the strength of
(2). For a *prescribed* family it can be stronger than a gap.
For existence of *some* admissible family in a fixed phase with
the forward cone it is also necessary. Indeed assume the positive
spectral edge is $m>0$ and the positive space is nonzero. At
each $k\ge1$ approximate a unit vector in the band
$[m,m+2^{-k}]$ within $1/4$ by a compact word polynomial of
norm at most two. Add these to a dense family with weights
$k^{-2}$ on the added subsequence. The gap gives (1) uniformly
on these vectors with constant $4/m^2$. For $t=2^k$ the
diagonal overlap for the added $k$th vector has real part
$\gtrsim e^{-mt}$ throughout a small fixed spatial ball.
Indeed the forward cone gives a cosine of at least $1/2$ for
energies up to $m+1$ there, the chosen band retains at least
$9/16$ of the squared norm before filtering, and the tail above
$m+1$ costs $O(e^{-(m+1)t})$. Hence
$B(t)\gtrsim k^{-4}e^{-2mt}$, while $D(2t)\lesssim e^{-2mt}$.
This proves (2). It uses knowledge of the gap and spectral
vectors, so it does not furnish the required independent bound.
