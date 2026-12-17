# E33. The exact midpoint error behind the averaged test

[Averaged criterion](E32-average.md) · [Gauge curvature](E29-ward.md) · [Strip checks](check_bridge_strip.py)

## 1. A cancellation at any coupling

In E32 notation define
$$
 D(f)=E\operatorname{Var}(f(Y)\mid A),\qquad
 J_f(A,Y)=E[P f(X)\mid A,Y]-\tfrac12(f(A)+f(Y)).
$$
Let $N_k(f)$ denote the numerator of $c_k$. Then
$$
 \boxed{\tfrac14D(f)-N_2(f)=
 \tfrac12\|(I-P^2)f\|_\pi^2-E\operatorname{Var}(J_f\mid A).}   \tag{1}
$$
Indeed the variance of $J_f$ at fixed $A$ is the squared norm of
$(M_A-\frac12 I)(f-\nu_A f)$, giving $N_2-N_1+D/4$ on average.
Also $D/2-N_1=\frac12\|(I-P^2)f\|^2$ by reversibility.

Thus one can attack a **signed difference**. An upper bound
$E\operatorname{Var}(J_f\mid A)\le \tfrac12\|(I-P^2)f\|^2-\delta D(f)$
for every $f$ gives E32 with $t=\sqrt{1/4-\delta}$. This is an
identity and a sufficient test. The positive term itself becomes
small on slow modes, so just dropping the error in (1) would be
in the wrong direction. The midpoint uses $P f$ and requires the
stationary chain. No unknown extensive vacuum energy appears.

## 2. What the error measures for a smooth diffusion

Here is a controlled infinitesimal calculation explaining the link
to Bochner curvature. It is for a diffusion, **not** an assumption
that the Wilson transfer is a heat semigroup. Take a fixed compact
Riemannian manifold without boundary, a smooth potential $V$,
$L=\Delta-\nabla V\cdot\nabla$, $P=e^{hL}$ with invariant
probability proportional to $e^{-V}$ and fixed smooth $f$.
As $h\downarrow0$,
$$
 \frac{\tfrac14D-N_2}{2h^2}\ \longrightarrow\
 \|Lf\|^2-\tfrac14 E\|\nabla^2f\|^2
 =E\left[\tfrac34\|\nabla^2 f\|^2+
     (\operatorname{Ric}+\nabla^2 V)(\nabla f,\nabla f)\right].   \tag{2}
$$
This is a fixed-function limit. It gives no uniform interchange
with the spectral supremum or the spatial-volume limit.

For details, condition on $A=a$ and write $Y=\exp_a y$,
$X=\exp_a x$ in normal coordinates. The two-step displacement
$y/\sqrt h$ tends in moments to $N(0,4I)$. To the required order
the conditional midpoint has mean $y/2$ and covariance $hI$.
More precisely its mean error is $o(h)$ in $L^2$ over endpoints
and covariance error is $o(h)$ there. To see the order, conjugate
$L$ by $e^{-V/2}$ to a scalar Schrödinger heat operator. The two
endpoint factors telescope, so no first-order drift remains in
the midpoint density. In the standard local heat parametrix for
each half, the leading amplitude is $1+O(d^2)$, and the potential
enters at order $h$. In the ball $|x|,|y|\le C\sqrt{h|\log h|}$,
the Riemannian volume factor is $1+O(h|\log h|)$ and
$d(X,Y)^2=|x-y|^2+O(h^2|\log h|^2)$. Thus the product density
relative to the flat Gaussian product has error $O(h|\log h|^2)$.
The same expansion at time $2h$ normalizes it. One may use a
larger fixed constant for the midpoint ball than for the endpoint
ball. Gaussian heat kernel upper bounds on the compact manifold
make the discarded joint probability smaller than any prescribed
power by enlarging the constants. Conditional errors in bounded
integrals there are controlled in squared mean by conditional
Jensen. These estimates justify the stated moment orders.

Taylor expansion, including $Pf=f+hLf+O(h^2)$, gives modulo a
function of $a$,
$$
 J_f(a,Y)=-\tfrac18\nabla^2 f_a[y,y]+o_{L^2}(h).
$$
Thus $E\operatorname{Var}(J_f\mid A)=
(h^2/2) E\|\nabla^2 f\|^2+o(h^2)$ by the Gaussian quadratic variance.
Expansion of the first term of (1) and integrated Bochner yield
(2). For the invariant link diffusion of E29, the right hand side
retains at least $3/(4d)$ of curvature from the gauge constraint,
in addition to the group Ricci and the signed potential Hessian.
A finite-stride Wilson analogue with a positive uniform remainder
at physical size remains open.

## 3. A complete finite-state experiment

Use $n$ adjacent free $\mathbb Z_2$ plaquettes as in
[the E21 pilot](check_purity.js). All $2^n$ orbit states enter.
The electric convolution has Fourier coefficient
$(\tanh\beta_e)^{2|j|+|j\oplus(j\ll1)|}$, with Hamming weights,
since the plaquettes selected by $j$ have that perimeter. The
magnetic half-weight is $\exp(-\beta_s|x|)$ up to a constant.
Use the positive top vector to form $P$ and compute the largest
generalized eigenvalue for $c_2$ on the quotient by constants.
The E31 column maximizes over **every pair of endpoints**.
These are floating-point diagnostics, without interval bounds.

| $n$ | $\beta_e,\beta_s$ | Stride | E31 $\rho$ | E32 $\sqrt{c_2}$ | E32 lower estimate | Direct gap |
|---:|---|---:|---:|---:|---:|---:|
| 1 | 1.6, 1.6 | 1 | .57003 | .001912 | 3.12880 | 3.22872 |
| 3 | 1.6, 1.6 | 1 | .78732 | .002285 | 3.03959 | 3.15704 |
| 6 | 1.6, 1.6 | 1 | .79682 | .002395 | 3.01594 | 3.13724 |
| 6 | 1.6, 1.6 | 2 | .00930 | .000004 | 3.13652 | 3.13724 |

For the anisotropic slow control $\beta_e=3.5,\ \beta_s=0.01$,
six coupled plaquettes and stride one, $\sqrt{c_2}=0.490559$,
the E32 estimate is $0.018885$ and the direct gap is $0.018952$.
The latter tests proximity to the threshold. The strip is neither
the four-dimensional gauge group experiment nor the E21 geometry.
The exercise tests how much is lost in the averaged sufficient
condition. Computing $P$ by diagonalization would already give
the gap on these small examples.
