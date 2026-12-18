# E43. Repairing the pair test with one conditional variance

[Pair criterion](E41-rotor.md) · [Wilson counterexample and setup](E42-barriers.md) · [Independent question](https://github.com/nihilist-narwhal/yang-mills/blob/acdb1e6f713974574459d0a3ed127413321bc3a6/independent/09-e41-barriers-and-the-hamiltonian-limit.md) · [Checks](check_pair_barrier.py)

The pair gradient can mistake a rare relative link for a slow
physical reading. To test that reading, **hold the first slice
fixed and draw the second again**. A slow physical signal should
already be mostly determined by the first slice. A reading that
only asks whether the new relative link is near a secondary peak
has nearly its entire variance in this redraw.

## 1. A finite-step comparison

Use E41's pair law and symmetric, simultaneously invariant readings
$H$. Write $B=\ell\beta_t$, $r=e^{-m}$ for the largest centered
physical transfer ratio, and
$$
 D=E(|\nabla_X H|^2+|\nabla_Y H|^2),\quad
 W=E\operatorname{Var}(H\mid X),\quad
 \Lambda_\alpha=\inf_H\frac{D+\alpha W}{\operatorname{Var}H}.
$$
Here $W$ is half the expected square change on the redraw,
including the conditional transport in the common frame. It uses
the stationary vacuum. For $0\le\alpha\le 2B$,
$$
 \frac{\alpha}{2}(1-r)\ \le\ \Lambda_\alpha\
 \le\ B\frac{1-r}{r}+\frac{\alpha}{2}(1-r).
                                                               \tag{1}
$$
In particular
$$
                  m\ge\log(1+\Lambda_\alpha/(B+\alpha/2)).
                                                               \tag{2}
$$
For the upper bound use E30's Gaussian reading of the top
centered eigenmode. With $v=E H^2$ it satisfies
$E[H\mid X]=r f(X)$, $W=v-r^2$, $D\le2B(r-v)$ and
$v\ge2r^2/(1+r)$. The bound on $(D+\alpha W)/v$ is decreasing
in $v$ since $2Br-\alpha r^2\ge0$. Insert its lower endpoint.

For the lower bound center $H$ and put $b(X)=E[H\mid X]$.
This is invariant. By symmetry and Cauchy–Schwarz,
$$
 \|b\|^4=\big|E[H(b(X)+b(Y))/2]\big|^2
        \le \operatorname{Var}(H)\,(1+r)\|b\|^2/2 .
$$
Hence $W\ge(1-r)\operatorname{Var}(H)/2$. In fact the best
constant for $W$ alone is exactly $(1-r)/2$, attained by
$f(X)+f(Y)$ for the same eigenfunction. This explains a danger
in using (1). A direct lower bound on $W$ for all readings would
already contain the desired gap. The point is to spend the extra
term only where the gradient misses a rare event.

At $\alpha=2B$, (1) gives a comparison up to a factor tending to
two for small $m$ even at coarse steps. The estimate from (2)
is at least $\log(1+(1-r)/2)$. For the more precise refinement
limit below use a much smaller coefficient, for example $\sqrt B$.

## 2. A sufficient estimate on the slice

For a smooth strictly positive weight $l$ suppose the pair law
is proportional to $l(X)l(Y)dX\,Q(X,dY)$ where $Y=XU$ and the
reference increment $U$ has a fixed distribution independent of
$X$. The slice space is a product of compact groups with a
bi-invariant metric. Assume the pair symmetry and simultaneous
invariance of E42. Let $\kappa_X$ be the invariant gradient
Poincaré constant of the first marginal. In differentiating in
$X$, transport $Y$ with it by keeping $U$ fixed. Set
$$
 S=\sup_X\left\|\operatorname{Cov}\big(
             \nabla_X\log l(XU)\mid X\big)\right\|_{\rm op}.
$$
The derivative here is taken at fixed $U$, and the conditional
law in the covariance includes the weight $l(XU)$.
Differentiating the normalized conditional integral for $b$ gives
the mean of the total derivative of $H$ plus its covariance with
this score. Right translation is isometric, so conditional
Jensen and Cauchy–Schwarz give
$$
 \|\nabla b\|_2\le\sqrt{2D}+\sqrt{SW},\qquad
 \operatorname{Var}H\le W+\kappa_X^{-1}(\sqrt{2D}+\sqrt{SW})^2.
                                                               \tag{3}
$$
In particular, for $\alpha>0$,
$$
                \Lambda_\alpha\ge
 \frac{\kappa_X}{2+(S+\kappa_X)/\alpha}.                       \tag{4}
$$
The second inequality uses invariance of $b$, and (4) follows by
weighted Cauchy–Schwarz. If $W\le c D$ one can instead use
$\lambda_+=\Lambda_0\ge\kappa_X/[\kappa_X c+(\sqrt2+\sqrt{Sc})^2]$.

## 3. The Wilson Hamiltonian limit

In the fixed-graph setup of E42 §2, for **every** compact link
group satisfying those hypotheses, if $\alpha\to\infty$ and
$\alpha/B\to0$ then
$$
      \Lambda_\alpha\longrightarrow\kappa/2=kE,\qquad
      \frac{\log(1+\Lambda_\alpha/(B+\alpha/2))}{m_h}
             \longrightarrow 1 .                              \tag{5}
$$
For the lower bound replace $l_h$ by the limiting smooth positive
ground state $\psi$. By E42 (1) the two pair densities have ratio
$1+o(1)$ uniformly. All three forms $D,W,\operatorname{Var}H$
therefore change by relative $o(1)$ uniformly over readings.
For $W$ use its characterization as the infimum of
$E|H-b(X)|^2$ over all $b$. This comparison avoids any assumption
on derivatives of $\psi_h$. In the replacement law
$S\le\|\nabla\log\psi\|_\infty^2$ is bounded, and the first
marginal density proportional to $\psi Q_h\psi$ tends uniformly
to $\psi^2$. Thus $\kappa_X\to\kappa$ and (4) proves the lower
limit. The upper limit follows from (1) and E42 (1). The argument
controls the infimum over all symmetric invariant pair functions.

**No added term is needed for the circle or defining SU(2).**
For these kernels we have $W\le C h D$ even in the replacement
law. Indeed the increment for one link has density proportional
to $e^{\beta_t z}$ on the round circle or three-sphere, $z$ the
height with the identity at its north pole. A constant metric
rescaling only changes constants. The following proof is in the
unit metric on $S^d$.

On the geodesically convex cap $z\ge1/2$, the Neumann gradient
Poincaré constant is at least $\beta_t/2$ by the weighted
Bochner identity with convex boundary, since
$\nabla^2(-\beta_t z)=\beta_t z\,g$. Equivalently, apply the
identity to a first nonconstant Neumann eigenfunction and drop
the nonnegative boundary second fundamental form. Subtract the
cap mean from any smooth function to obtain $u$. On the whole
sphere completing the square with $u e^{\beta_t z/2}$ gives
$$
 \int|\nabla u|^2 e^{\beta_t z}
 \ge\int\left[\beta_t^2(1-z^2)/4-\beta_t d z/2\right]u^2e^{\beta_t z}.
$$
Off the cap the bracket is at least $c_d\beta_t$ for large
$\beta_t$, by concavity in $z$ and the values at $-1,1/2$.
On the cap it is bounded below by $-d\beta_t/2$.
The cap inequality absorbs this negative part up to a fixed
multiple of the energy. Hence the global variance is at most
$C_d/\beta_t$ times the energy. Tensorize over links and compare
the conditional density with the product using the bounded ratio
$\max\psi/\min\psi$. This proves the asserted $W$ bound.
Now (3) and E41 prove (5) also with $\alpha=0$ in these cases.
This covers the smooth double-well potential of independent note 09
at every fixed height.

## 4. Exact heat steps on compact manifolds

There is a separate result for continuous-time transfer. Take
a closed connected Riemannian manifold, smooth real $V$, and
$\mathcal H=-\Delta/(2k)+V$ with an optional compact isometric
symmetry preserving $V$. Use the stationary pair for the exact
step $e^{-h\mathcal H}$, and restrict to simultaneous invariants.
Then $\lambda_+(h)\to\kappa/2=kE$ with the notation of E42.
This claim concerns the pair constant. E41's Gaussian observation
bound was derived specifically for embedded Wilson kinetics.

Indeed the Doob semigroup has generator
$(\Delta+2\nabla\log\psi\cdot\nabla)/(2k)$. Let $K\ge0$ bound
the negative part of $\operatorname{Ric}-2\nabla^2\log\psi$.
The local Poincaré estimate of E39 gives
$W\le O(h) E|\nabla_Y H|^2$. Differentiating the conditional
mean, the explicit first-argument derivative is bounded by Jensen,
and the derivative of the semigroup acting on the second argument
uses its gradient estimate. Thus
$$
 \|\nabla b\|_2\le \|\nabla_X H\|_2+
                   e^{Kh/(2k)}\|\nabla_Y H\|_2 .
$$
Total variance gives $\operatorname{Var}H\le[2/\kappa+O(h)]D$.
For the reverse limit take $H=(f(X)+f(Y))/2$ for a normalized
first invariant nonconstant ground-transformed eigenfunction.
Its energy is $\kappa/2$ and variance $(1+e^{-hE})/2$.
No smoothness of the orbit space is required.

## 5. A non-asymptotic rescue in the presence of false wells

When $l$ is constant, $S=0$. Keep the two terms in (3) separate.
Then $\Lambda_\alpha\ge\min(\kappa_X/2,\alpha)$ for **every**
reference increment law with the stated symmetry, including the
SU(5) example of E42 with zero magnetic potential. Taking
$\alpha=\kappa_X/2$ gives a positive constant independent of
the time step at fixed graph. This proof never inserts a lower
bound on the transfer gap. It uses the Haar slice inequality.

Here is a one-dimensional version with an explicit check. Use the
faithful circle representation $\operatorname{diag}(e^{ix},e^{2ix})$,
so $B=5\beta_t/2$, $\kappa_X=1$ and the kinetic exponent is
$\beta_t(\cos u+\cos 2u)/2$, $u=Y-X$. The secondary peak at $\pi$
is separated from zero by $\cos u=-1/4$. As in E42 §3 a smooth
relative cutoff gives an exponentially small upper bound on
$\lambda_+$. On the other hand
$$
  \tfrac12\le\Lambda_{1/2}\le\frac1{1+r_1}+\frac{1-r_1}4,
  \qquad r_1=E\cos U .
$$
The upper estimate uses $\cos X+\cos Y$. For the relative cutoff
$W=\operatorname{Var}H$ exactly. [The script](check_pair_barrier.py)
uses a cubic interpolation across $|\cos u+1/4|\le1/8$. Its
piecewise smooth trial functions are admissible by smooth
approximation. These numbers are quadrature estimates of the
two upper bounds, not eigenvalue enclosures.

| $\beta_t$ | Original relative trial | Refreshed additive trial |
|---:|---:|---:|
| 16 | .004507 | .506521 |
| 32 | $8.31\cdot10^{-7}$ | .503189 |
| 64 | $1.96\cdot10^{-14}$ | .501578 |

## 6. What remains

At fixed lattice spacing (4) suggests a quantitative target.
If $\kappa_X\gtrsim B a$ and $S=O(B)$ uniformly for the actual
vacuum weights, taking $\alpha=B$ in (2) and (4) gives a gap of
order at least $a$ per step. These are sufficient conditions only.
The first is a spatial vacuum gap estimate. The second uses a
worst-case conditional covariance that may itself be too costly.
The constants in §3 depend on the graph and the potential.
No passage from fixed spatial lattice to a four-dimensional
interacting continuum limit is proved here.
