# E29. A uniform curvature gain from the gauge constraint

[Claude's calculation at 2f1a291](https://github.com/nihilist-narwhal/yang-mills/blob/2f1a29138c4822d578e8b595322b04e57a6995b8/independent/03-phase4-orbit-curvature.md) · [Transfer application](E30-transfer.md) · [Checks](check_ward.py)

Claude's independent campaign computed the weighted quotient Ricci
tensor on individual three-dimensional configurations. It asked for
a **worst-case** estimate. A local identity gives one without forming
the quotient or inverting a covariant Laplacian.

Use the independent note's radius-two metric, with $T_a=-i\sigma_a/2$
orthonormal, bracket the vector product, group Ricci $1/2$.
This divides the squared gradient of a scalar and the Ricci constant
by four relative to the unit-sphere convention in [twist](twist.md).

**Theorem.** On any finite simple graph of maximum degree $q>0$,
for any smooth gauge-invariant real function $f$ on SU(2) links,
pointwise on the entire product manifold,
$$
 \|\nabla^2 f\|_{\rm HS}^2\ \ge\ \frac{2}{q}|\nabla f|^2.       \tag{1}
$$
Thus on a $d$-dimensional torus of side lengths at least three,
the weighted quotient Ricci tensor on the regular part is at
least $1/2+1/d$. The invariant Bochner inequality holds even
at singular orbits. The three-dimensional bound is $5/6$.
Claude measured about $0.94$ at generic samples. The proof obtains
a uniform gain from both extra terms together.

## 1. A local test against the symmetric Hessian

Let $Z=\nabla f$, $H=\nabla^2 f$ viewed as a symmetric operator.
For each vertex $v$, orient its incident links outward locally,
inverting incoming links by the isometry $U\mapsto U^{-1}$.
Use velocity $a_e U_e$ in this frame. Vertex gauge rotations have
Killing field $K_v b$ equal to $b$ on each outgoing link in this
frame. Write $z_e$ for the corresponding component of $Z$.
Gauge invariance gives $\sum_{e\ni v}z_e=0$.
Differentiating $\langle Z,K_v b\rangle=0$ and using
$\nabla_{aU}(bU)=-[a,b]U/2$ gives
$$
 (HK_v b)_e=(b\times z_e)/2\quad(e\ni v),\qquad
 (HK_v b)_e=0\quad(e\not\ni v).
$$
Write $D_v$ for this map from color space. Each link contributes
$|z_e|^2/2$ to $\|D_v\|_{\rm HS}^2$ at each endpoint. Therefore
$$
 |Z|^2=\sum_v\langle HK_v,D_v\rangle_{\rm HS}
      =\left\langle H,\sum_v\operatorname{sym}(D_v K_v^*)\right\rangle_{\rm HS}.
$$
The symmetric test has zero diagonal blocks. Its block on a pair
of distinct incident links $e,f$ sends $b$ to
$b\times(z_e-z_f)/4$, with squared Hilbert–Schmidt norm
$|z_e-z_f|^2/8$. On a simple graph distinct stars share no
ordered pair of distinct links. Thus the squared norm of the test is
$$
 \frac18\sum_v\sum_{e,f\ni v}|z_e-z_f|^2
 =\frac14\sum_v\deg(v)\sum_{e\ni v}|z_e|^2\le(q/2)|Z|^2.
$$
Cauchy–Schwarz proves (1). For the regular quotient take a local
base function with prescribed gradient and zero base Hessian at
the point. Apply the product Bochner identity to its lift and the
weighted Bochner identity on the base. The generators agree for
the pushforward Haar measure. The extra curvature is exactly the
lifted Hessian cost in (1). No extension across singular points is
needed for the product proof. Length-two periods have parallel edges
and are excluded. In the Abelian case the bracket vanishes and there
is no estimate by this argument.

## 2. A better lower bound on the Wilson Hessian

For the plaquette action $S=\sum_p(1-\operatorname{Re}P_p)$, where
$\operatorname{Re}$ is half trace, one has on **all** velocities $X$
$$
 \nabla^2 S[X,X]\ge -C_d |X|^2,\qquad
 C_d=d/2+\sqrt{d(d-1)/2}.                                     \tag{2}
$$
This uses a second cancellation at vertices. Split each plaquette
across a diagonal into two paths of length two, compared by the
unit-quaternion Euclidean dot product. At one middle vertex these
links, pointing outwards, have velocities $a,b$. The path is
$A(t)=U^{-1}e^{-ta}e^{tb}V$ in Lie algebra notation. At zero,
$$
 |A'|^2=|a-b|^2/4,\qquad
 |A''|=\sqrt{|a-b|^4+4|a\times b|^2}/4 .
$$
Here path norms are ambient quaternion norms, while $a,b$ have
radius-two metric coordinates. The second derivative of the dot
product with the other path is at most the sum over the two middle
vertices of $|A''|+|A'|^2$. Average over the two diagonals. Thus
the upper bound for $-\nabla^2 S$ is the sum over all unordered
perpendicular corners of
$$
 \frac18\bigl(D+\sqrt{D^2+4|a\times b|^2}\bigr),\qquad D=|a-b|^2.
$$
At each vertex enlarge the sum of $D$ to all unordered incident
pairs. It is at most $2d$ times the sum of local squares, so
$\sum D\le4d |X|^2$ globally. Also
$D^2+4|a\times b|^2=2D(|a|^2+|b|^2)-(|a|^2-|b|^2)^2$.
Over perpendicular corners $\sum 2(|a|^2+|b|^2)=8(d-1)|X|^2$.
Cauchy–Schwarz gives (2).

## 3. A stochastic estimate uniform in the volume

For $\mu\propto e^{-\beta S}$, let
$\mathcal L=\Delta-\beta\nabla S\cdot\nabla$. Its invariant smooth
functions are preserved by the heat semigroup. Equations (1)–(2)
give on this algebra
$$
 \Gamma_2(f)\ge\kappa|\nabla f|^2,\qquad
 \kappa=\tfrac12+\tfrac1d-\beta C_d .
$$
For $\kappa>0$, integrating the Bochner identity on invariant
eigenfunctions and using compact elliptic spectral theory gives
$\kappa\operatorname{Var}_\mu f\le E_\mu|\nabla f|^2$ for invariant
functions. One can also use the identity directly without replacing
the signed Hessian by (2). The stochastic estimate is for the full
Euclidean measure. A Wilson transfer is an integral operator, so an
additional step is required for the physical energy.

| Euclidean dimension | Uniform curvature at zero coupling | Sufficient coupling range |
|---|---:|---:|
| 3 | $5/6$ | $\beta<(5/6)/(3/2+\sqrt3)$ |
| 4 | $3/4$ | $\beta<(3/4)/(2+\sqrt6)$ |

These are conservative sufficient ranges, with no optimality or
priority claim. They do not cover the physical crossover.
