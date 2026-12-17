# What a slow Wilson mode must do with its color

[Map](proof-map.md) · [Window argument](window.md) · [Checks](check_twist.py)

A soft Fourier wave in the [free comparison](joint.md) can use the
same color frame everywhere. In the SU(2) Wilson measure, following
the links around two squares usually gives two rotations with
different axes. Could a response chosen after seeing the entire
configuration avoid that conflict by living only in lucky regions?

**Finite result.** For every low stochastic mode the mean squared
twist of its link gradient is at least $c/\beta$ times the gradient
energy. The estimate includes concentration on rare fields, has
no volume factor and holds with an arbitrary fixed spatial pin.
A signed curvature term can pay this cost. We compute the term
exactly and exhibit the wrong sign even for a local loop gradient
on arbitrarily weak backgrounds.

**Physical status.** The stochastic generator differentiates link
variables. Physical time translation has a different generator.
Under the [fixed-pin hypotheses](fixed-pin.md#1-setup-and-hypotheses)
a zero physical gap would force the special cancellation in §4.
Its exclusion remains open.

## 1. Which twist to measure

Use a four-dimensional periodic lattice with all lengths at least
four. Fix the spatial links at time zero, leaving all other links
free. Use the unit round quaternion metric and Wilson potential
$S=\beta\sum_p(1-\operatorname{Re}P_p)$ with $\beta\ge1$, one
orientation per elementary square. Write $E$ for expectation with
density proportional to $e^{-S}$ on free links. All constants below
are uniform in the pin. Put
$$
 L=-\Delta+\nabla S\cdot\nabla,\qquad
 g_\mu(x)\cdot v=\left.\frac{d}{dt}u(\ldots,e^{tv}U_\mu(x),\ldots)
                         \right|_{t=0}
$$
for imaginary quaternions $v$, with $g=0$ on fixed links. Take $u$
real and invariant under gauge changes off the pin. Its gradient
transforms at the starting vertex. Write
$$
 T_i h(x)=\operatorname{Ad}_{U_i(x)}h(x+\hat i),\quad
 D_i=T_i-I,\quad G=E\sum_{x,\mu}|g_\mu(x)|^2 .
$$
Define the random sum
$$
 Q(g)=\sum_{x,i,\mu}' |D_i g_\mu(x)|^2 .
$$
Omit just $i=\mu=0$ with $x+\hat 0$ on the pin. This convention
comes from the divergence identity in §3. All spatial differences
are counted. Without a pin count all terms. Use $\nabla^2 u$ for
the Riemannian Hessian in **configuration space**.

**Claim.** For any $\eta>0$ there is a finite $C_\eta$ such that
$$
 G\le C_\eta\beta\,E Q(g)+
             \frac{\eta}{\beta}E\|\nabla^2 u\|_{\rm HS}^2 .       \tag{1}
$$
For $E(Lu)^2\le G$ this implies
$$
                         \beta E Q(g)\ge cG .                    \tag{2}
$$
In particular this covers every superposition with stochastic
spectrum in $[0,1]$. On the product of unit three-spheres,
integration of the weighted Bochner formula gives
$$
 E(Lu)^2=E\|\nabla^2u\|_{\rm HS}^2+2G+E\nabla^2 S[g,g].         \tag{3}
$$
Here 2 is the Ricci curvature in a unit direction. Each plaquette
contributes at most $\beta(\sum_{e\in p}|g_e|)^2$ in absolute
second variation by the geodesic product rule. Each link meets six
plaquettes. Thus $E\|\nabla^2u\|^2\le24\beta G$ in the stated
range and $\eta=1/48$ suffices. Compact elliptic spectral truncations
are smooth at every fixed pin.

## 2. Why choosing the field adaptively does not help

**One link.** Conditional on everything else a free link $q$ has
density $\rho\propto e^{h\cdot q}$ on $S^3$ with $|h|\le6\beta$.
For any unit four-vector $n$, $r\le1/4$ and smooth vector $f$,
$$
 E_q[1_{\{|q\cdot n|\le r\}}|f|^2]
 \le Cr\left(\sqrt\beta\, E_q|f|^2+
                 \sqrt{E_q|f|^2\, E_q|\nabla_q f|^2}\right).    \tag{4}
$$
Indeed put $b=f\sqrt\rho$ in Haar measure. In the coordinate
$s=q\cdot n$ on $|s|\le1/2$ the volume density and the radial
metric are bounded above and below. Along each fixed angular
direction bound $\sup |b|^2$ on that interval by its average
plus $2\int|b||\partial_s b|$. Integrate over the strip and
use Cauchy–Schwarz. To control the derivative put $V=-h\cdot q$.
Integration by parts gives
$$
 \int|\nabla b|^2=E_q|\nabla f|^2+
 E_q\left[|f|^2\left(\tfrac12\Delta V-\tfrac14|\nabla V|^2\right)\right]
 \le E_q|\nabla f|^2+9\beta E_q|f|^2 .
$$
This strip estimate allows $f$ to respond to the very link being
tested.

**Two loops.** At an off-pin site $x$ use the positive spatial
squares $(1,2),(1,3)$. At a pin site use $(0,1),(0,2)$ instead.
For each square the second edge of the positive path starts away
from $x$, is free, and appears in only that square of the pair.
The chosen squares never use the omitted time difference of $Q$.
Let $v,w$ be the imaginary parts of their holonomies based at $x$.
Declare a pair bad if either vector has distance below $r$ from
the other's span. Conditional on all but the first square's second
edge, the first bad event lies in a strip as in (4). Choose a unit
imaginary normal perpendicular to $w$ and pull it back by the
orthogonal map from the free quaternion to the holonomy. Reverse
roles for the other event. No independence assumption is needed.

On a good pair, for all $z$,
$$
 \sum_{p=1,2}|(I-\operatorname{Ad}_{P_p})z|^2
 =4(|v\times z|^2+|w\times z|^2)\ge 2r^2|z|^2 .
$$
The least eigenvalue before the factor 4 is at least
$|v\times w|^2/(|v|^2+|w|^2)$. For $z=g_\mu(x)$ telescope around
each loop using isometric transports. Each loop costs at most four
times the sum of its four squared differences. Summing uses each
difference a bounded number of times.

Apply (4) on the two bad events with $f=g_\mu(x)$. The differentiated
link differs from the gradient link, so the derivatives here are
mixed Hessian blocks in the product metric. Their squared norms
sum to at most a constant times the full squared Hessian norm.
With $r=\delta/\sqrt\beta$, $0<\delta\le1/4$, this yields
$$
 G\le C\delta^{-2}\beta E Q+C\delta G+
 C\delta\sqrt{G E\|\nabla^2u\|^2/\beta}.
$$
Absorb with Young's inequality and choose $\delta$ sufficiently
small depending on $\eta$. This proves (1) without discarding
any exceptional configurations.

## 3. The signed term that can cover the cost

For one positive plaquette in directions $i<j$ based at $x$, let
$$
 A=g_i(x),\quad B=T_i g_j(x),\quad C=T_j g_i(x),\quad D=g_j(x),
 \qquad P=U_i(x)U_j(x+\hat i)U_i(x+\hat j)^{-1}U_j(x)^{-1}.
$$
Write $P=(p,w)$ in real and imaginary parts, $k=A+B-C-D$, and
define the signed sum $K=\sum_p K_p$ by
$$
 \begin{aligned}
 K_p={}&(p-1)|k|^2
 +2 w\cdot\big[A\times B+C\times D-(C+D)\times(A+B)\big]\\
 &+2 C\cdot(\operatorname{Ad}_{P^{-1}}-I)B .
 \end{aligned}                                                   \tag{5}
$$
Then for gauge-invariant $u$ as above,
$$
             \nabla^2 S[g,g]=\beta(Q+K).                         \tag{6}
$$
Every summand in $K$ vanishes at flat holonomy.

**Derivation.** Along the product geodesic the plaquette equals
$e^{tA}e^{tB}P e^{-tC}e^{-tD}$. Cycle $P$ to the front inside the
real part, then differentiate twice. The result for $1-\operatorname{Re}P(t)$
is $p|k|^2$ plus the cross-product term in (5).

To rewrite the sum of $|k|^2$ put $b=\sum_i D_i^*g_i$. Expansion
on the full periodic lattice gives
$$
 \sum_p|k|^2+\|b\|^2
 =\sum_{x,i,j}|D_i g_j(x)|^2+
         2\sum_{i<j}\langle g_i,[T_i,T_j^*]g_j\rangle .
$$
The bracket means $T_iT_j^*-T_j^*T_i$. Apply $T_j$ to both
entries in the inner product. Since $T_j T_i T_j^*=
\operatorname{Ad}_{P^{-1}}T_i$, this gives the last term of (5).
Infinitesimal gauge invariance gives $b=0$ off the pin. On the
pin only the normal component remains, and its squared norm is
exactly the time difference omitted in $Q$, by isometry. This
proves (6). For arbitrary variations subtract the off-pin
divergence squared from $Q+K$.

## 4. The precision a physical argument would need

Normalize the [window target](window.md#1-a-finite-window-inequality)
$H$ to unit variance and fix a physical duration $B_0>0$. Under
the hypotheses there a zero physical gap allows
$E|\nabla H|^2/(\beta a^2)$ arbitrarily small in the prescribed
limits. The pin is now averaged. The target is centered given the
raw pin. For any small $\epsilon>0$ take such a window with
ratio at most $\epsilon^2$ and put
$$
 \lambda=\epsilon\beta a^2,\qquad u=1_{(0,\lambda]}(L)H .
$$
Then $E|H-u|^2\le\epsilon$ by the spectral theorem. The kernel
consists of pin functions by connectedness and positivity. The
projection preserves off-pin gauge invariance by symmetry. For
$\beta\asymp\log(1/a)$ we have $\lambda\le1$ eventually. In
particular $G>0$, (2) holds and the identity (3) forces
$$
 0\le \frac{\beta E K+E\|\nabla^2u\|^2+2G+\beta E Q}{G}
      =\frac{E(Lu)^2}{G}\le\epsilon\beta a^2 .                    \tag{7}
$$
Thus there must be a **negative signed correlation** of the
plaquette curvature with the response of this particular
prediction. It pays at least $(2+c)G$ in addition to the Hessian
cost. Even modes at a strictly positive finite physical scale can
have stochastic rates of order $\beta a^2$. Proving just that
the leading terms cancel would leave the issue undecided.

**Open test.** It would suffice to show that these projections
cannot retain almost all the window variance while the remainder
in (7) is arbitrarily small compared with $\beta a^2$. The
remainder identity alone rewrites a spectral quotient. The new
restriction is (2) and the explicit local form (5) of the
compensating term. A useful next comparison would condition on
a block exterior and track how much of the signed sum is
explained by the response inside the block. Such a comparison
must keep the Hessian cost of changing that response. A bound
for the absolute size of the plaquette alone loses the sign.

## 5. Why small plaquettes and exact gradients are insufficient

Here is a pointwise test with the pin present. Set spatial links
$U_1=e^{\theta{\bf i}}, U_2=e^{\theta{\bf j}}$ and all other
links to one, also at the pin. At time $s$ put $f_s=\sin(\pi s/N)$
for $0\le s\le N$, where $N$ is the time period. Vary the two
angles by $+t f_s,-t f_s$ respectively. This gives a divergence-free
$g$ with $g_1=f_s{\bf i}$ and $g_2=-f_s{\bf j}$.

It is the gradient at that configuration of a sum of **local**
gauge-invariant observables. Use $1-\operatorname{Re}P$ for
the $2\times1$ rectangle minus the same expression for the
$1\times2$ rectangle in the $(1,2)$ plane, summed over spatial
translations with weights $f_s$. On constant angles $x,y$ its
value per translation before weighting is
$8\sin^2 x\sin^2 y(\sin^2 y-\sin^2 x)$.
Translation symmetry makes the derivatives constant in space.
For general constant axes this expression has the additional
factor equal to the squared sine of the angle between the axes
by the quaternion commutator formula. Its angular derivative
vanishes at orthogonal axes. Divide by
$-16\sin^5\theta\cos\theta$ for $0<\theta<\pi/2$ to obtain $g$.

Write $q_N=4\sin^2(\pi/(2N))$, $b_\theta=4\sin^2\theta$. Directly,
$$
 \frac{Q}{\|g\|^2}=q_N+b_\theta,\quad
 \frac{K}{\|g\|^2}=-2b_\theta,\quad
 \frac{\nabla^2 S[g,g]}{\beta\|g\|^2}=q_N-b_\theta .
$$
The two spatial mismatches contribute $b_\theta$. The spatial
plaquette energy divided by $\beta$ along the variation is
$2(\sin^2\theta-\sin^2(t f_s))^2$. Time plaquettes give the
ordinary differences of $f_s$. For any small positive $\theta$
the action therefore bends downward for large enough $N$.
This example rules out pointwise positivity of the action
Hessian on such gradients. It makes no claim about typicality
or the full averaged Bochner expression.

## 6. Checks

Run `python3 -B -W error check_twist.py`. The script checks the
two-axis inequality on 2,000 pairs, the shifted commutator and
boundary identity for arbitrary variations, and (6) with the
divergence correction against independent finite differences of
the action. The largest observed error divided by $Q$ at
$\beta=1$ was $1.1\times10^{-9}$ rounded. For $N=24$ the
normalized second variation in §5 was $+0.01351136$ at
$\theta=.03$ and $-0.02275657$ at $\theta=.10$. These are
floating-point consistency checks. They give no estimate of a
physical mass.
