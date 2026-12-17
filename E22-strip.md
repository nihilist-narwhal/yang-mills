# E22. Which Wilson loops see the slowest pairing signal?

[Periodic pairing](E21-pairing.md) · [Numerical checks](check_strip.js) · [Why local noise matters](#5-why-local-noise-matters)

**Research result for a free spatial ladder.** Take $n$ square
plaquettes in one row, periodic time of even circumference $s$, and
isotropic SU(2) Wilson parameter $\beta$. Both electric and magnetic
weights are $\exp(\beta\,\mathrm{ReTr}(U)/2)$. Take limits **first**
$\beta\to\infty$ at fixed $s,n$, **then** $s\to\infty$ at fixed $n$,
**then** $n\to\infty$. This is a narrow open strip with isolated flat
orbit. It has no spatial torus modes. The asymptotics below provide
a test of detectors, not a gap estimate for four-dimensional boxes.

Draw two independent periodic configurations and pair their two near
slices with the opposite slices correctly or with a swap. As in E21
let $\Delta=1-\int\sqrt{pq}$ for these two pairing laws $p,q$.
Keep both near slices in full. Apply the same measurement separately
to each far slice with independent noise. Write $\eta=\Delta_{\rm obs}/\Delta$
for the fraction of the defect retained. It is an experiment on two
probability laws, not the accuracy of a fitted classifier.

In the ordered limits above, the following conclusions hold.

| Far-slice measurement | Fraction of the leading defect |
|---|---|
| All exact individual plaquette traces | $\Theta(1/n)$, allowing arbitrary joint decoding |
| Also every contiguous interval of lengths 2 through fixed $L$, with independent Gaussian noise of fixed positive variance in the rescaled readings | Still $\Theta(1/n)$ |
| Exact trace around the entire perimeter alone | Tends to $64/\pi^4\simeq0.657023$ |
| Exact interval traces through length four | 1 at every fixed $n$ after the first two limits |

Noise is added to $2\beta(1-\mathrm{ReTr}(U)/2)$, so it is already
small on the original trace scale. Constants in the noisy upper
bound can depend very badly on $L$ and the noise level. The interval
and perimeter measurements are different experiments. The numbers
do not add.

## 1. Fixed-strip weak-coupling limit

Take the spanning tree of all bottom edges and vertical rungs.
The remaining oriented top links $U_i$ are independent Haar under
the reference measure. Simultaneous conjugation is the residual
symmetry. The loop on $[i,j]$ is the product $U_i\cdots U_j$ up to
orientation and conjugation. Use quaternion exponential coordinates
$U_i=\exp(X_i/\sqrt\beta)$ with imaginary vectors $X_i\in\mathbb R^3$,
on the principal ball.

On the invariant space the electric step is independent central
multiplication on every original edge followed by tree gauge fixing.
This follows by temporal gauge on one step and projection on site
gauge invariants, equivalently by Haar integration over the temporal
links. The independent densities are proportional to
$\exp(\beta\,\mathrm{ReTr}(g)/2)$ and the step commutes with gauge
averaging. The spatial half-weight, with a scalar removed, is
$\prod_i \exp[(\beta/2)(\cos(|X_i|/\sqrt\beta)-1)]$.

After rescaling, electric increments converge to independent standard
three-vector normals. The differential of the tree gauge fixing at
identity adds the oriented increments around each elementary square.
For example it adds the top increment minus the bottom increment
and the difference of the two rung increments. Contributions from
transport along the common tree stem cancel at first order. Thus
the output is $X$ plus Gaussian noise with covariance $C\otimes I_3$,
where $C$ has diagonal 4 and nearest off-diagonals $-1$. Conjugation
averaging becomes simultaneous rotation averaging.

Here are details ensuring convergence of kernels and powers.
Haar probability in one rescaled coordinate has density
$j_\beta(X)=(2\pi^2\beta^{3/2})^{-1}\mathrm{sinc}^2(|X|/\sqrt\beta)$
on the principal ball, with $\mathrm{sinc}(r)=\sin r/r$. The
normalized one-link electric density relative to Haar is bounded by
$C_0\beta^{3/2}$ for $\beta\ge1$ by integrating a ball of radius
$\beta^{-1/2}$ in the group. In rescaled Lebesgue coordinates it
is dominated by $C_1 e^{-c|X|^2}$ using $1-\cos r\ge 2r^2/\pi^2$
and tends to the standard normal density.

Condition on increments of the tree edges. Each output top link is
the corresponding input with its independent top increment and known
left and right factors, so its conditional density relative to Haar
is just a translate. For fixed rescaled input, output and tree increments,
solving for the top increment and differentiating at identity gives
the Gaussian translate just described. The scaled Haar density bound
permits dominated convergence over the tree variables. Multiplying
the orbit kernel by the square roots of the two product Haar Jacobians
realizes it on Lebesgue space, extended by zero outside the balls.
The ratio of these Jacobians at any two fixed points tends to one.
The electric kernel after this conjugation is bounded by a constant
depending on $n$. The magnetic halves supply a bound
$C_n e^{-c(|X|^2+|Y|^2)}$, still valid under rotation averaging.

Consequently there is Hilbert–Schmidt convergence to the simultaneous
rotation projection of
$$
 A(X,Y)=c_n\exp\left[-\frac{|X|^2+|Y|^2}{4}
 -\frac12 (X-Y)^T(C^{-1}\otimes I_3)(X-Y)\right].
$$
The exact overall constant is immaterial. The unprojected limit
commutes with rotations. The projected operator keeps its invariant
eigenfunctions and sets the other eigenvalues to zero. Group lifts of
the two recorded orbits may be taken independently and uniformly.
Hilbert–Schmidt convergence implies the same for fixed positive integer
powers by telescoping. The normalized squared half-time kernels
therefore converge in $L^1$, giving total variation convergence of the
full pairing laws.

For elementary traces, the known monotone conversion to $|X_i|^2$
is exact inside the principal ball. For any interval $I$ its rescaled
reading tends pointwise to $|\sum_{i\in I}X_i|^2$. Noisy readings
converge in total variation by translation continuity of Gaussian
densities and dominated convergence. For the single exact perimeter,
replace the first group coordinate by $U_1\cdots U_n$ and retain the
others. This invertible Haar-preserving transformation in group
coordinates tends in the chart to replacing $X_1$ by $\sum_i X_i$.
Its inverse converges at every fixed chart point and its chart Jacobian
tends to one by the Haar formula. Applied to the smooth limiting
density this gives $L^1$ convergence by pointwise convergence and equal
mass (discard the vanishing tails outside the charts). The perimeter
can now be read as a squared radius exactly. For several noiseless
intervals we only need weak convergence and lower semicontinuity of
squared Hellinger distance, treated in §4.

## 2. The pairing experiment becomes one conditional variance

The orthonormal sine vectors $w_{ki}=\sqrt{2/(n+1)}\sin(ki\pi/(n+1))$
diagonalize $C$ with $c_k=4-2\cos(k\pi/(n+1))$. In the coordinates
$S_k=\sum_i w_{ki}X_i$ the kernel is a product of Mehler kernels.
For each scalar coordinate the square of the normalized ground vector
is Gaussian of variance $v_k=\sqrt{c_k/(c_k+4)}$ and each Hermite
degree costs eigenvalue ratio
$$
 r_k=\exp[-\operatorname{arcosh}(1+c_k/2)].
$$
Indeed the exponent in that coordinate is
$-(1/4+1/(2c_k))(x^2+y^2)+xy/c_k$. Completing the square against
the ground vector gives a Gaussian transition with regression $r_k$
and stationary variance $v_k$.

Write $\Omega$ for the product ground vector and $\mu=\Omega^2$.
No linear Hermite mode is invariant under simultaneous rotations.
The largest excited eigenvalue ratio on invariants is $r_1^2$,
simple since $r_1>r_2$ when $n>1$ and the only invariant quadratic
in $S_1$ is its squared length. The centered unit eigenfunction in
vacuum probability space is
$$
 f(X)=\frac{|S_1|^2-3v_1}{\sqrt6\,v_1}.
$$

Let $\epsilon=r_1^s$. The normalized half-time kernel, hence the
positive square root of the antipodal density, relative to
$\mu\otimes\mu$, is $1+\epsilon f(x)f(y)+o_{L^2}(\epsilon)$.
This follows by the spectral expansion and square summability at fixed
$n$. Subtracting the two square roots for the pairing experiment
gives first-order term $\epsilon(f(x)-f(z))(f(y)-f(v))$.
The full defect is $2\epsilon^2+o(\epsilon^2)$.

After a fixed observation channel the same expansion replaces each
far $f$ by its conditional mean under $\mu$. Indeed the new square root
is the conditional $L^2$ norm of the old one relative to the vacuum
experiment including the independent noise. The remainder is bounded
by conditional norm contraction. For $1+\epsilon h$, differentiating
the conditional norm at zero gives $E[h\mid\mathrm{record}]$,
with difference quotient dominated by $(E[h^2\mid\mathrm{record}])^{1/2}$.
Thus the leading fraction for far record $Y$ is exactly
$$
 \boxed{\eta_n(Y)=\operatorname{Var}_\mu(E[f(X)\mid Y]).}
$$
This argument uses full near slices. Coarsening both sides would
change the formula.

## 3. The perimeter and a linear benchmark

For the exact perimeter observe $|\sum_i X_i|^2$. By Gaussian
regression the conditional expectation of the normalized centered
square of one three-vector given the squared length of another
is the latter normalized centered square times their scalar
correlation squared. Hence the explained fraction is the **fourth**
power of that correlation. Write $b_k=\sum_i w_{ki}$. Then
$$
 \eta_n(\mathrm{perimeter})=
 \left(\frac{b_1^2v_1}{\sum_k b_k^2 v_k}\right)^2
 \longrightarrow \frac{64}{\pi^4}.
$$
For even $k$ the weight vanishes. For odd $k$,
$b_k^2=2\cot^2(k\pi/(2n+2))/(n+1)$. Thus $b_k^2/n$ is
dominated by a constant times $k^{-2}$, sums to one, and the
first weight tends to $8/\pi^2$. Each fixed $v_k$ tends to the
same positive limit. For $n=2$ the perimeter gives exactly the
slow mode.

For the elementary readings, $F=\sum_i|X_i|^2=\sum_k|S_k|^2$
already gives squared correlation $v_1^2/\sum_k v_k^2=\Theta(1/n)$.
The best linear score on all the individual squares gives
$c^T B^{-1}c$, where $V=v(C)$ is the single-color covariance,
$B_{ij}=V_{ij}^2$ and $c_i=v_1 w_{1i}^2$ by Wick's formula.
These are only lower bounds on optimal nonlinear prediction.

| Squares | Perimeter fraction | Best linear fraction on elementary readings |
|---:|---:|---:|
| 2 | 1 | 0.43548 |
| 8 | 0.77502 | 0.11948 |
| 32 | 0.68677 | 0.03143 |
| 128 | 0.66445 | 0.00802 |

[Check the numbers and Gram reconstruction](check_strip.js). The
nonlinear upper bound is a separate argument below.

## 4. Exact intervals of length at most four suffice

Write $Q_{ij}=|X_i+\cdots+X_j|^2$, zero on empty intervals.
Then for $i<j$
$$
 2 X_i\cdot X_j=Q_{ij}-Q_{i+1,j}-Q_{i,j-1}+Q_{i+1,j-1}.
$$
Short intervals give the Gram band through distance three.
Consecutive triples span $\mathbb R^3$ almost surely by nonsingularity
of the Gaussian density. Express each new vector in the previous
three by solving their Gram system, then fill all its earlier dot
products. The full Gram matrix determines $f$. A possible common
reflection ambiguity does not affect this observable.

At fixed $s$ the noiseless rescaled readings converge weakly to
these Gaussian interval readings. The limiting observed defect is
a lower bound on the liminf of the observed defects by lower
semicontinuity of squared Hellinger distance (equivalently take
the supremum over finite continuity partitions). The full defect
converges and upper-bounds every observed one. After $s\to\infty$
the lower and upper ratios therefore both tend to 1. This squeeze
does not require knowing that the noiseless observation experiment
converges in total variation for fixed $s$.

## 5. Why local noise matters

Keep the exact individual squared lengths. Optionally include
$Y_I=|\sum_{i\in I} X_i|^2+\sigma Z_I$ for all intervals of
lengths 2 through fixed $L$, with independent standard normals $Z_I$
and fixed $\sigma>0$. We prove $\eta_n\le C(L,\sigma)/n$ **for
the best measurable decoder**. With no extra readings take $L=1$.

### A. Augment the record until independent sign flips remain

Reveal each vector up to its own sign, a more informative observation
than its length. Write $X_i=s_i a_i$ with fixed measurable representatives
and signs $s_i=\pm1$. Let $J=V^{-1}$. Conditional on the representatives
and the noisy readings, the sign density is proportional to the product
of the following positive factors:
$$
 \exp[-J_{ij}s_i s_j\,a_i\cdot a_j]\quad(i<j),\qquad
 \exp\left[-\frac{(Y_I-|\sum_{i\in I}s_i a_i|^2)^2}{2\sigma^2}\right].
$$
Each factor $F$ is invariant under flipping all its signs at once.
Set $m_F=\min F$ over its finitely many sign choices. Given the
actual signs, independently flag the factor closed with probability
$m_F/F$ and open otherwise. Reveal the flags. The conditional sign
weight now uses $m_F$ on closed factors and $F-m_F$ on open ones.
Connect the sites of each open factor. The sign law is invariant
under independent flips of these connected components. Reveal also
the relative signs within each component. The remaining common signs
are independent fair coins. This augmentation is used only for an
upper bound, so it may reveal much more than a physical measurement.

### B. The components have summable spatial tails uniformly in n

The precision $J=(I+4C^{-1})^{1/2}$ satisfies
$|J_{ij}|\le C_0 e^{-c_0|i-j|}$. For example expand
$\sqrt{1+4/z}$ at 4 on a circle of radius 3. The spectrum of $C$
is in $[2,6]$ and powers of $C-4I$ are banded. The Taylor remainder
is geometrically small. Also $\|V\|\le1$.

For a cut between sites $k,k+1$, put
$$
 A_k=\sum_{i\le k<j}|J_{ij}|(|X_i|^2+|X_j|^2).
$$
This bounds the total log max/min ratios of pair factors crossing it.
Each individual pair has open probability at most its log ratio.
Consider the $d$ cuts between two sites at distance $d$.
Except with probability $Ce^{-cd}$, $\sum_k A_k\le C_1 d$
over these cuts. Indeed this is a weighted sum of squared vector
lengths with nonnegative weights of bounded maximum and sum $O(d)$:
a pair of range $l$ crosses at most $l$ cuts and there are at most
$l$ such pairs per cut. For diagonal weight matrix $D$ the Gaussian
quadratic form has moment generating function
$\det(I-2tV^{1/2}D V^{1/2})^{-3/2}\le e^{Ctd}$ for small fixed
$t>0$, by the norm and trace bounds. Exponential Markov gives the
claim for large $C_1$.

Also, outside probability $Ce^{-cd}$, the sum of $|X_i|^2$ and
$Z_I^2$ for sites and intervals in the segment enlarged by $2L$
is $O_L(d)$ by the same bound. Consequently at least half the
cuts have both $A_k$ and all these local quantities within $L$
of the cut bounded by fixed constants. To see this, sum the local
quantities over cut neighborhoods, counting each at most $O_L(1)$
times, and discard at most one quarter of cuts for each of the
two bounds. On such cuts every crossing interval factor has bounded
log ratio since all candidate sums and the realized reading are bounded.

Take $R=\max(L,\lceil\sqrt d\rceil)$. The probability that any
open pair longer than $R$ crosses one of these $d$ cuts is at most
$Cd\sum_{l>R} l e^{-c_0l}$ by the expected log ratios. Among the
good cuts select at least $c_L\sqrt d$ spaced more than $R$ apart
for large $d$. This selection uses the realized vectors and noise,
before the flags. Conditional on those data the selected cuts involve
disjoint sets of factors of range at most $R$. Each has probability
at least a fixed $\delta>0$ that all those factors close, by the log
ratio bounds and conditional independence. A connection must cross
every cut. A union bound for the long pairs and $(1-\delta)^{c_L\sqrt d}$
for the short ones therefore give
$$
 \Pr(i\leftrightarrow j)\le C e^{-c\sqrt{|i-j|}} .
$$
No independence of the original vector coordinates was needed.

### C. A fourth-moment cancellation

Let $U_D=\sum_{i\in D} w_{1i}X_i$ for each component $D$, defined
up to its common sign after the augmentation. Put $G=\sum_D|U_D|^2$.
It is the conditional expectation of $|S_1|^2$. Averaging the
fourth power over the independent signs gives
$$
 E[|S_1|^4\mid\mathrm{augmented}]
 =G^2+4\sum_{D<E}(U_D\cdot U_E)^2
 \ge \frac53G^2-2\sum_D |U_D|^4.
$$
The inequality uses $\operatorname{tr}(B^2)\ge(\operatorname{tr}B)^2/3$
for $B=\sum_D U_D U_D^T$. The full $S_1$ is an isotropic Gaussian
three-vector, so $E|S_1|^4=\frac53(EG)^2$ **exactly**. Hence
$$
 \operatorname{Var}G\le\frac65 E\sum_D|U_D|^4 .
$$
Since $|w_{1i}|\le\sqrt{2/(n+1)}$, expansion of the right hand
side costs $O(n^{-2})$ times a sum over quadruples of sites in the
same component weighted by the product of their lengths. For span
$d$ there are at most $O(n(d+1)^2)$ ordered quadruples. Cauchy–Schwarz,
uniform Gaussian eighth moments and the connection bound on the
extreme sites give a summable factor $Ce^{-c\sqrt d/2}$. Thus
$\operatorname{Var}G=O(1/n)$. Divide by $6v_1^2$ and use monotonicity
of explained variance under augmentation. The elementary lower bound
in §3 finishes the proof.

## 6. What this tests

The perimeter works here because the first spatial sine vector has
one sign and large overlap with a constant. On a wider graph the
lowest eigenspace and holonomy constraints must be recomputed.
The ordered limit first isolates the Gaussian saddle, then separates
the first eigenmode at each fixed width. Mode spacings shrink with
length, and the ladder's transverse boundary keeps $c_1$ above 2.
Neither feature justifies extrapolation to a growing four-dimensional
torus. The small components in §5 rely on one-dimensional cuts.
A useful next test is to let both spatial dimensions grow and compare
the perimeter with a detector weighted by the lowest curl modes.
