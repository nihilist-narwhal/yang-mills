# Two controls with a closing spectral edge

[Wall map](walls.md) · [Checks](check_walls.py)

These are deliberately different models. The first has SU(2)
links and a local action encoding a free scalar. The second
removes linear access to a scalar by a local sign symmetry.
Neither is a counterexample to the Yang–Mills conjecture.
They test which inferences really use the fundamental Wilson
interaction.

## 1. A scalar in local link data

Take a four-dimensional periodic array of $N^4$ cells. A cell
at each spatial position and time contains a private spatial
square of four SU(2) links with independent reference Haar
measure. For example place these squares at the low corners
of disjoint two-by-two-by-two spatial blocks, leaving other
links as spectator Haar variables. The model is local and
translation invariant in **cell** units. The cell mesh is $a$,
$Na=R$, and $\beta=C_0\log(1/a)$ for a sufficiently large
fixed $C_0$. Use $q_x$ for the real quaternion part of the
oriented product on square $x$. Put $\phi_x=\sqrt\beta\,q_x$.
Use weight relative to Haar proportional to
$$
 \prod_x h(q_x)\exp\left[-\tfrac12\sum_{x\sim y}
        (\phi_x-\phi_y)^2-\tfrac12\mu^2\sum_x\phi_x^2\right],
 \qquad \mu^2=N^{-2}+a^2 M^2,                               \tag{1}
$$
with each edge counted once and $M\ge0$. Take positive smooth
$h$ equal to $(1-q^2)^{-1/2}$ on $|q|\le1/2$ and one for
$|q|\ge 3/4$, interpolating by a smooth convex combination
inside. The weight is invariant under vertex gauge actions.
Temporal reflection positivity follows from the positive
kernel $e^{\phi\phi'}$ and the within-slice factors. The
links on adjacent squares interact through products of traces.
There is no Wilson electric transition between slices.

### Gaussian comparison and edge

A Haar square product has density proportional to
$\sqrt{1-q^2}$ in the scalar coordinate. Hence the law of
$\phi$ is a Gaussian of precision $Q=-\Delta+\mu^2$ multiplied
by a product of cutoffs between zero and one, all equal to one
on $\max|\phi|\le\sqrt\beta/2$. The Gaussian variance at a site
is bounded uniformly in $N$ since
$$
 N^{-4}\sum_{j\in\mathbb Z_N^4}
   (\mu^2+4\sum_\nu\sin^2(\pi j_\nu/N))^{-1}\le C .
$$
Use centered frequencies and sum shells. The probability of
leaving the central event is at most $2N^4e^{-c\beta}$.
Choose $C_0$ so this is $o_R(a^{30})$ at each fixed $R$.
The same comparison applies with any common observation kernel
on the central event. In particular expectations of the linear
statistics below and their squares agree to negligible error
by Gaussian tails or Cauchy–Schwarz.

At noncoincident times the spatial Fourier modes have periodic
covariance
$$
 \frac{e^{-\kappa d}+e^{-\kappa(N-d)}}{2\sinh\kappa(1-e^{-N\kappa})},
 \qquad
 4\sinh^2(\kappa/2)=\mu^2+4\sum_{i=1}^3\sin^2(p_i a/2).
$$
This follows by solving the one-dimensional difference equation
with the delta source. The field with continuum normalization
$a^{-1}\phi$ has the corresponding free covariance after
spacetime smearing. For fixed smooth periodic smears this
also follows by Fourier summation, using rapid decay of the
smears and the preceding shell bound. First send $a\to0$ at
fixed $R$, then $R\to\infty$. At $M=0$ the regulator disappears
and momenta approach zero. The zero Fourier cell contributes
$O(R^{-2})$ to a fixed compactly supported smearing. The
limiting free scalar is gapless. For $M>0$ the one-particle
edge is $M$. This comparison is for the scalar sector.

### An explicit readout

Choose the spatially constant unit vector $v$ and a temporal
average of $m=1/a$ successive slices (integer mesh sequence),
in a unit physical window away from the pin. Use the target
$$
 H=\sum_{x} w_x\phi_x,\qquad
 w_{(\mathbf x,j)}=\frac{\sqrt{2a\omega}}m v_{\mathbf x}
                      1_{\{j\ \mathrm{in\ window}\}},\qquad
 \omega=\sqrt{M^2+R^{-2}}.
$$
The spatial mode has correlation over one physical unit close to
one at small $\omega$ as seen by the periodic formula. At
$M=0$, $R$ large and pin distance $R/2+O(1)$, conditioning on
the pin removes a nonzero part of its variance but leaves a
variance of order one. For example at exact antipodes the
normalized point variance conditional on the pin tends to
$\tanh(1/2)$ in the successive limits. Time averaging over a
bounded window has the same limit there. The observed pin can
always be subtracted from a target by conditional expectation
without changing its residual variance. This uniform spatial
mode is a **finite-volume diagnostic**. The continuum assertion
above uses the whole spectrum of momenta.

Every link derivative of a half trace has norm at most one.
The squares are disjoint and $\|w\|^2=2a^2\omega$, hence
$$
                  E|\nabla H|^2\le 8\beta a^2\omega .
$$
Observe the links outside the pinned slice in independent
standard Gaussian noise with means $\sqrt t\,U_e$. Estimate
$q_x$ by taking the scalar part of the ordered product of
the four readings divided by $t^2$, conjugating reversed
edges. This is conditionally unbiased and has conditional
variance at most $(1+4/t)^4-1$ by multiplicativity of the
quaternion norm. Independent square noises give
$$
 R_H(t)\le 2\beta a^2\omega\,[(1+4/t)^4-1].                  \tag{2}
$$
At $t=C_*\beta$ this is $O(a^2\omega)$. At the other extreme
the radius and leaf cancellation argument in window.md
applies separately to the unpinned squares. At $t=a/\log(1/a)$
the mean-square gain is a vanishing fraction of the conditional
variance by $N^4 t^4=o_R(1)$. The two endpoints alone therefore
allow a closing coefficient.

## 2. Why a fourth power appears in the middle

A more quantitative test uses the same $H$ with the pin
values known. Define $u(t)=\min(t^4,t)/\beta$. Let $Q_D$
be the principal submatrix of $Q$ after deleting the known
slice. For $0<t\le C_*\beta$, there are absolute positive
constants, independent of mesh, with
$$
 w^*(Q_D+C u(t)I)^{-1}w-o_R(a^2)
 \le R_H(t)\le
 w^*(Q_D+c u(t)I)^{-1}w+o_R(a^2).                            \tag{3}
$$
Here $w$ is restricted to the unpinned sites. The controls
below justify both inequalities, including the small tail
comparison. The upper estimate needs no approximation to the
nonlinear optimal decoder.

**Upper.** The unbiased estimates of $\phi$ just used have
uncorrelated errors orthogonal to the true field, each
variance at most $C/u(t)$. For any linear estimate using
these readings and the true pin, its noiseless squared error
in the cutoff law is bounded by the Gaussian one divided by
the Gaussian cutoff normalizer, which is $1-o_R(a^{30})$.
Add the noise variance. Minimize this upper bound by the
ordinary Gaussian linear estimator with diagonal noise
$C/u(t)$. Its posterior covariance is $(Q_D+c u(t)I)^{-1}$.
The normalization error is negligible by bounded variance
of $H$ for each fixed $R$.

**Lower.** Work first with the uncut Gaussian field and the
known value of its pin. Generate the latent link variables
conditional on a trace $q=b(\phi/\sqrt\beta)$, where $b$
equals identity on $[-1/2,1/2]$ and smoothly saturates within
$[-3/4,3/4]$ with bounded derivative. Conditional on the trace,
three links along a path are independent Haar, and the
product has uniform imaginary direction. Choose the fourth
link to close the product. With this parametrization the
link derivatives in $\phi$ are bounded by $C/\sqrt\beta$.
The conditional Fisher information in a single square's noisy
observations is at most $Ct/\beta$ by revealing all auxiliary
Haar variables and the imaginary direction.

For $t\le1$ the sharper bound is $Ct^4/\beta$. Relative to
standard Gaussian readings $y$, the square likelihood is
$$
 p_\phi(y)=e^{-2t}E_\phi\prod_{i=1}^4
                  e^{\sqrt t\,y_i\cdot U_i} .
$$
Any proper subset of links is independent Haar, even conditional
on the trace. In the derivative only the product of the four
factors $e^{\sqrt t\,y_i\cdot U_i}-1$ survives. Differentiating
the preceding sampling rule bounds the derivative by
$C t^2(1+|y|)^4 e^{C|y|}/\sqrt\beta$. Also $p_\phi\ge e^{-2t}$
by Jensen. Squaring, dividing by the likelihood and integrating
against standard Gaussian proves the claim.

The joint score for the unpinned Gaussian coordinates and the
observations has second moment at most $Q_D+C u(t)I$ as a
matrix. The prior score has covariance $Q_D$ at fixed pin,
the conditional likelihood scores have mean zero and are
independent across cells given the field. Integration by
parts in the unpinned coordinates pairs the score with
any estimation error of $H$ to give $\pm w$. Cauchy–Schwarz
optimized over the score direction gives the left resolvent
in (3). Pin link frames are immaterial once the pin traces
are known, by the conditional product law.

For passage back to the compact model use its optimal
conditional mean clipped at $\sqrt\beta\sum |w_x|$. This
does not change the estimate there. Its square is at most
$C_R\beta a^{-2}$ by Cauchy–Schwarz. On the central event
the two experiments agree, with the Gaussian pin providing
the true pin traces there. Outside it use the clipping bound
and the Gaussian fourth moment. The resulting errors are
$o_R(a^2)$. This finishes (3).

For the spatially constant mode and fixed physical period,
the tridiagonal Dirichlet precision has lowest eigenvalue
comparable to $a^2$ and $w$ has a nonvanishing relative
overlap with its first sine vector for a window near the
antipode. Thus (3) has order
$a^2/(a^2+u(t))$ with constants allowed to depend on $R,M$.
At high precision $u(t)$ of order one the coefficient scales
as $\omega$ by (2) and the bounded norm of $Q_D$.
The precision of the first substantial gain at fixed $R$
has order $(\beta a^2)^{1/4}$. The *average* log slope over
a long interval between that scale and one approaches four.
This does not assert a pointwise derivative bound.

## 3. Hiding the sign

The first control is visible to a linear sum of local traces.
Here is a stricter test of whether eliminating such sums is
sufficient. Return to the uncut Gaussian field on the same
four-dimensional torus at $M=0$. Take independent fair signs
$s_x$ and record only
$$
              X_x=s_x\phi_x,\qquad \tau_{xy}=s_xs_y .
$$
The signs implement a local $\mathbb Z_2$ gauge symmetry. This
connection is exactly flat with trivial global holonomies.
It is a separate control with no pin information. In particular
it has no claim to a finite-temperature Wilson conditional law.

For any path $\gamma$ from $x$ to $y$ the string
$X_x\prod_{e\in\gamma}\tau_e X_y$ equals $\phi_x\phi_y$.
All even observables of the Gaussian field can be accessed.
The squared normalized spatial mode with its mean subtracted
has order-one variance and persists across a fixed physical
window as $R\to\infty$. Its normalized covariance is the
square of the underlying mode correlation by Wick's formula.
In infinite volume the even sector has zero edge, since
two-particle energies can approach zero together.

### Every bounded-range additive test misses this mode

Let $Y$ be a normalized real low Fourier coordinate of the
four-dimensional Gaussian field (including the constant mode),
with frequency indices fixed as $N$ grows. The projection of
$Y^2-1$ on the span of **all sums of local functions** of
$(X,\tau)$ of fixed lattice range has norm $O(1/\sqrt{\log N})$.
Allow any number of terms, arbitrary spatial weights and
arbitrary square-integrable local functions.

To see this, average over signs. A local function becomes
an even function of the underlying field on its support.
Conditional averaging is a contraction. Its projection onto
the second Gaussian chaos is a centered quadratic supported
on that same finite set, by expanding in an orthonormal
basis of the span of the local Gaussian variables and
completing the basis. Only this chaos pairs with the target.
Thus it suffices to test centered quadratics with kernels
$K(x,y)$ supported on $|x-y|\le d$ for fixed $d$.

In the unitary discrete Fourier basis let $\lambda_k$ denote
the precision eigenvalue. Group ordered frequency pairs by
their total index $q$ modulo $N$. For a symmetric kernel its
squared Gaussian norm after centering is
$$
             2\sum_{q,k}\frac{|B_q(k)|^2}
                               {\lambda_k\lambda_{q-k}},
$$
where $B_q(k)$ is the double Fourier coefficient of the kernel
at $(k,q-k)$. For each $q$ this is a trigonometric polynomial
in $2\pi k/N$ of fixed degree, by the restriction on separation.
The coefficients of the polynomial may depend on $N,q$.

For fixed $q$ and coefficient vector $b$ the inner sum is
at least $c N^4\|b\|^2$ by discrete orthogonality and the
bounded upper spectrum of $Q$. It is also at least
$$
       c_q N^4\log N\, |B_q(0)|^2-C_d N^4\|b\|^2 .
$$
Indeed restrict to $2(1+|q|)\le |k|\le N/8$. The weights are
comparable to $N^4/|k|^4$ and the deviation from $B_q(0)$ is
at most $C_d |k|\|b\|/N$. Sum shells and use
$|x+y|^2\ge |x|^2/2-|y|^2$. Combining the bounds shows that
the fraction of the squared norm at any fixed pair is
$O(1/\log N)$, since for fixed $k$ the deviation is
$O_d(\|b\|/N)$ with constants depending on $k$. This proves
the projection estimate by Cauchy–Schwarz for any fixed
finite set of low modes.

The same vanishing conclusion holds for a normalized spatial
zero mode on a specified **time slice**, squared and centered.
Its expansion in normalized temporal Fourier modes has
squared weights proportional to $1/\lambda_{(0,j)}$.
The relative tail above index $J$ is $O(1/J)$ uniformly in
$N$, by comparison to $(1+j^2)^{-1}$. Truncate before the
large-$N$ limit and then send $J$ to infinity, using Gaussian
fourth moments. The argument is uniform in the time slice
and applies to their bounded-weight time averages.

Thus even excluding every fixed-range additive readout cannot
alone exclude a zero edge. Here the string product transports
relative sign perfectly. [The Wilson string test](walls.md#5-can-a-thin-path-carry-that-sign-in-the-wilson-theory)
explains why the analogous single thin transport loses signal
in the actual model.

## 4. Finite-size warning

The [check script](check_walls.py) uses the exact variance
of the unbiased noisy square product, $[(1+4/t)^4-1]/4$.
Every nonconstant term in its noise expansion is isotropic in
four real coordinates and different subsets are orthogonal.
At $m=256$, $\beta=1024\log m$, $M=0$ and $t=\beta$, the
Gaussian covariance comparison for the best linear estimator
from these products gives the following values.

| Physical period | Pinned starting variance | Error divided by $a^2$ |
|---:|---:|---:|
| 4 | .38094 | 1.98692 |
| 16 | .44143 | .49673 |
| 64 | .45692 | .12418 |
| 256 | .46082 | .03105 |

For the hidden sign test in §3 take the normalized constant
mode on the full four-dimensional torus, squared and centered.
Optimization over all sums of single-site functions and over
all sums of nearest-neighbor functions gives these **fractions
of variance explained**.

| Side $N$ | Site only | Including nearest neighbors |
|---:|---:|---:|
| 8 | .9654 | .9875 |
| 64 | .9414 | .9632 |
| 256 | .9261 | .9472 |
| 1024 | .9113 | .9317 |
| 4096 | .8969 | .9167 |

For this invariant target average over translations and cubic
symmetries, then project onto second chaos. Both operations
preserve the pairing and contract the norm. The surviving
kernels are spanned by the identity and nearest-neighbor
adjacency, accessible via $X_x^2$ and $X_x\tau_{xy}X_y$.
Equivalently their multipliers are 1 and $N^2\lambda_k$.
Define $S_j=\sum_k(N^2\lambda_k)^{-j}$. The site fraction is
$1/S_2$. The second fraction is the quadratic form of the
inverse Gram matrix with rows $(S_2,S_1),(S_1,N^4)$ on
$(1,1)$. The program integrates the fourth power of a
one-dimensional heat trace and checks the small sides by
direct summation. The drift of $S_2$ per unit log size is
about $1/(8\pi^2)$. Both fractions tend to zero despite the
high values at accessible sizes. These numerical results
use Gaussian formulas, without a four-dimensional Wilson
simulation or certified quadrature intervals.
