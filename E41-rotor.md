# E41. Time reversal removes the rotor winding obstruction for additive readings

[Independent note 07](https://github.com/nihilist-narwhal/yang-mills/blob/25339c7d2a6b94cb4da141ef9046f46b953236d3/independent/07-review-e35-e37-and-metastability.md) · [E30](E30-transfer.md) · [E35](E35-transfer.md) · [Numerical checks](check_rotor_even.py)

Claude's note 07 reviews E35–E37 at commit cdd08be. It also gives
a good reason to avoid a full space-time Langevin gap. Its winding
test on the rotor is a time sum of smooth pair readings. There is
a further restriction in E30. **Each summand is symmetric under
interchange of its two endpoints**, with parallel transport reversed.
The Gaussian smoothing uses their sum. The winding test is odd.

Orthogonality to one bad test would prove very little. Here we bound
the entire symmetric additive class on the rotor. Its best gradient
constant is asymptotic to $1/(4\beta)$, while the unrestricted
space-time constant is at most $O(\beta^2 e^{-2\beta})$. A simpler
single-pair argument already gives the correct leading physical mass.
For Yang–Mills it leaves a symmetric pair estimate open.

## 1. A restricted Wilson criterion

Use E35's compact group, representation, normalization $\ell$ and
metric. In temporal gauge the neighboring spatial slices $X,Y$ have
density proportional to $l(X)l(Y)e^{\beta X\cdot Y}$ as in E30.
Define $\lambda_+$ as the infimum of
$$
 \frac{E(|\nabla_X H|^2+|\nabla_Y H|^2)}{\operatorname{Var}H}
$$
over nonconstant smooth **symmetric, simultaneously gauge-invariant**
pair functions. The two gradients are on the original group links
of the two slices in the common frame. Then the lattice transfer
gap obeys
$$
                     m\ge\log(1+\lambda_+/(\ell\beta)).       \tag{1}
$$
Indeed for each positive nonvacuum ratio $r$ the Gaussian reading
$H(X+Y)$ in E30 is in this class, with variance $v\ge2r^2/(1+r)$.
The sum of the squared gradients is at most twice $\ell$ times
the squared ambient gradient in $X+Y$. Its expectation is thus at
most $2\ell\beta(r-v)$ by E30 (2). This gives
$\lambda_+\le2\ell\beta(r/v-1)\le\ell\beta(1-r)/r$.

This is a midpoint-only variant of [the earlier pair test](bridge.md#2-a-comparison-on-actual-group-links).
It needs neither off-center Brownian bridge readings nor gradients
in the temporal links. The stationary vacuum factors in $l$ are
essential. At lattice spacing $a$ a uniform $\lambda_+\gtrsim\ell\beta a$
would suffice for a positive physical transfer gap. Obtaining it
on the interacting trajectory is open.

## 2. The single pair on the rotor

Take uniform $X$ on the circle and $Y=X+\phi$ with independent
increment of density $w(\phi)=e^{\beta\cos\phi}/(2\pi I_0(\beta))$.
The metric is the usual angle metric and $\ell=1$. No gauge
invariance is imposed. For **every** $\beta>0$,
$$
      \lambda_+\ge1/2,\qquad m\ge\log(1+1/(2\beta)).
$$
Split a symmetric function into orthogonal Fourier sectors for
simultaneous rotation of both arguments. In sector $k\ne0$,
$(\partial_X+\partial_Y)H=ikH$, so its pair energy is at least
$k^2 E|H|^2/2$.

Sector zero is $g(\phi)$ with $g$ even and pair energy $2E|g'|^2$.
On $[0,\pi]$ the density decreases. It is a positive mixture of
uniform densities on $[0,t]$, including $t=\pi$, by writing
$w(x)=w(\pi)+\int_x^\pi -w'(t)\,dt$. On every such interval the
Dirichlet–Neumann inequality for $g-g(0)$ gives
$$
         \int_0^t |g-g(0)|^2\le (2t/\pi)^2\int_0^t|g'|^2.
$$
Integrate the inequality and use evenness. This gives
$\operatorname{Var}g\le4E|g'|^2$ and proves the claim.
The argument for (1) only needs the constant-norm embedding,
which here is the unit circle.

For comparison the exact gap is $-\log r$, $r=I_1(\beta)/I_0(\beta)$.
Indeed the Fourier eigenvalues $r_k=I_{|k|}/I_0$ are positive by
the exponential series. For $k\ge1$ integration by parts gives
$r_k=(\beta/k)E[\sin\phi\sin(k\phi)]\le\beta E\sin^2\phi=r$.
Laplace expansion gives $m\sim1/(2\beta)$, so the lower bound
has the exact leading constant. Its derivation did not use the
transfer eigenvalues.

## 3. Even the space-time additive criterion survives

On the infinite stationary chain let
$F_n=\sum_{j=0}^{n-1}H(X_j,X_{j+1})$ with a centered smooth
symmetric $H$. Define $V,D$ as the limits of $\operatorname{Var}F_n/n$
and $E|\nabla F_n|^2/n$ respectively, summing gradients over all
angles. Take $\kappa_+=\inf_H D/V$ over these readings with $V>0$.
This is the order of limits used in E30. Then
$$
 \boxed{\quad \frac1{4(\beta+1)}
 \le\frac{1-r}{4-2r}\le\kappa_+\le\frac{1-r}{1+r}\quad}.       \tag{2}
$$
Thus $\kappa_+\sim1/(4\beta)$.

For a single rotation sector set $A=E|H|^2$, $u=\partial_X H$,
$v=E|u|^2$, $e_X=e^{ikX}$, $e_Y=e^{ikY}$ and
$b=E[H\overline{e_X}]$, $c=E[u\overline{e_X}]$.
The conditional means given $X$ are $be_X,ce_X$ by covariance.
For $k\ne0$,
$$
 V=A+2|b|^2/(1-r_k),\qquad D=2(v+|c|^2).
$$
Indeed the covariance at distance $j\ge1$ is $|b|^2r_k^{j-1}$
by the Markov property and symmetry. For the gradient, the
incoming and outgoing derivatives at an interior site are
conditionally independent with **the same** conditional mean.
The two ends have negligible cost per step. Both forms split
across sectors. In sector zero $b=0$, hence $V=A$ and $D\ge A/2$
by §2.

For $k\ne0$, §2 gives $D\ge k^2 A/2$. There is also
$D\ge k^2|b|^2$. To see this, differentiate the simultaneous
rotation and use exchange symmetry to obtain
$ikb=E[u(\overline{e_X}+\overline{e_Y})]$. Split the second
factor along $e_X$ and its orthogonal complement. Weighted
Cauchy–Schwarz gives
$$
 k^2|b|^2\le(v+|c|^2)
   \left[\tfrac12(1+r_k)^2+1-r_k^2\right]\le 2(v+|c|^2).
$$
Thus $V/D\le2+2/(1-r)$ in all sectors. The test
$H=(e^{iX}+e^{iY})/2$ gives $D=1$ and $V=(1+r)/(1-r)$, proving
the upper bound. Real and imaginary parts give the same quotient.
Finally $r=\beta E\sin^2\phi\le2\beta(1-r)$ gives the first
inequality of (2). The rotor version of E30 uses squared
differential bound four for the stacked adjacent sums, giving
$m\ge2\operatorname{arsinh}\sqrt{\kappa_+/(4\beta)}$.
This too recovers the leading mass.

## 4. Check of the unrestricted obstruction

For the explicit winding trial in independent note 07 choose the
odd primitive with $g(0)=0$, $g'=1-e^{-\beta\cos\phi}/I_0(\beta)$.
It is smooth periodic. Direct integration gives
$$
       \operatorname{Var}_w g'=I_0^{-2}(1-I_0^{-2}),\qquad
       \operatorname{Var}_w g\sim1/\beta .
$$
For the second estimate $g$ is uniformly bounded and differs
from $\phi$ by exponentially little on $[-\pi/2,\pi/2]$. The
complement has exponentially small probability, and the ordinary
Laplace expansion applies. Therefore the winding energy divided
by its variance is asymptotic to $4\pi\beta^2 e^{-2\beta}$.
Here neighboring derivatives **subtract**. The variance per bond
is $\operatorname{Var}_w g$ by independent increments on the
infinite chain. To upper bound the long periodic Poincaré constant
one can take a fixed window first, then let the window grow as
in E30. This avoids treating the finite circle increments as
independent. The winding trial supplies an upper bound only.

[The check](check_rotor_even.py) uses that exact derivative
variance to avoid cancellation. The symmetric trial is a numerical
minimum on four symmetrized Fourier pairs in each of six sectors.
It gives an upper estimate for the restricted constant.

| $\beta$ | Winding trial | Lower bound on $\kappa_+$ from $r$ | Symmetric trial | Upper bound from $r$ |
|---:|---:|---:|---:|---:|
| 4 | .05337 | .064045 | .064588 | .073236 |
| 8 | .00008154 | .030413 | .031401 | .033466 |
| 16 | $3.878\cdot10^{-11}$ | .015397 | .015642 | .016143 |
| 32 | $2.015\cdot10^{-24}$ | .007753 | .007815 | .007938 |

**Boundary of the result.** Time reversal alone on arbitrary path
functions would allow a squared winding. Here the additive structure
and symmetry of each reading matter. For Yang–Mills, E30 still has
this symmetry, but the continuous common rotation used in §2 on the
rotor has no automatic analogue acting nontrivially on all physical
gauge-invariant modes. Time-even barriers could persist. The
four-dimensional topological-freezing analogy in independent note
07 remains heuristic. A Monte Carlo autocorrelation measured for
another dynamics does not prove a Langevin inequality.
