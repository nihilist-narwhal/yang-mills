# E39. Asymptotic recovery of the spectral gap on a fixed compact diffusion

[E38 test](E38-redraw.md) · [E33 small-step expansion](E33-midpoint.md) · [Independent note 06, part B](https://github.com/nihilist-narwhal/yang-mills/blob/24422bb0cf6d5dfe2937ee088f6c36bed7c2db62/independent/06-conjecture-h-and-e33.md)

**Theorem.** Let $L=\Delta-\nabla V\cdot\nabla$ on a connected
compact smooth Riemannian manifold without boundary, $V$ smooth,
and $P=e^{hL}$. Optionally pass to the orbits of a compact Lie group
acting isometrically and preserving $V$. Suppose there are nonconstant
invariant functions. Use the first positive eigenvalue $\lambda$
of $-L$ on this space. For the **orbit** chain (or the original
chain with trivial group) and $j=4,5$,
$$
       T_{p_j}(h)=\tfrac12-\tfrac12 h\lambda+o(h),\qquad
       \lim_{h\downarrow0}\frac1{2h}\log\frac{1-T_{p_j}}{T_{p_j}}
       =\lambda .
$$
The supremum is over all square-integrable readings. The curvature
lower bound can be negative. In particular this applies to a fixed
finite graph with compact connected link group, product bi-invariant
metric and smooth gauge-invariant magnetic potential in a Hamiltonian
$-\Delta+W$. Its positive smooth ground state $\psi$ is gauge
invariant by simplicity. Subtracting the ground energy and conjugating
by $\psi$ gives the diffusion with $V=-2\log\psi$. A constant kinetic
coefficient can be absorbed into time. This concerns the exact
continuous-time semigroup. It supplies no uniform comparison with
discrete Wilson time steps.

## 1. The quadratic error disappears for fixed smooth functions

Use $D,N_k,M,g,B_j$ from E38 and write $L_0=D/2-N_1$ to distinguish
the margin from the generator. First work upstairs. In normal
coordinates at $a=A$ write $x=\exp_a^{-1} X$, $y=\exp_a^{-1} Y$.
Use a smooth cutoff inside a fixed normal ball. For a bounded
symmetric form $H$ at $a$ set
$$
        q_H(y)=H[y,y]-4h\operatorname{tr}H .
$$
For $H=\nabla^2f_a$, E33 §2 gives
$$
        (I-2M)g=q_H(y)/4+o_{L^2}(h).
$$
Here $L^2$ includes the endpoints. For any such uniformly bounded
forms depending measurably on $a$ we also have
$$
                  M q_H=q_H/4+o_{L^2}(h).
$$
Indeed averaging over a new endpoint given $X$ gives
$H[x,x]-2h\operatorname{tr}H+o_{L^2}(h)$ by the one-step
generator expansion at $X$ with $a$ fixed. The Laplacian at the
origin on the quadratic is $2\operatorname{tr}H$ and the
first-order term vanishes there. Conditional expectation given
$A,Y$ then uses the midpoint second moment $yy^*/4+hI+o_{L^2}(h)$
from E33. The resulting expression is $q_H/4$. Compactness and
the cutoff give uniform bounds in $a$ for bounded $H$. Thus
$\|F(M)g\|_{L^2}=o(h)$.

### Why observation of orbits still works

As in E38 §3 the orbit redraw at $a$ is $M'=\Pi M\Pi$ where
$\Pi$ conditions on $[Y]$ given $a$. For a principal point $a$
let $H_\perp$ be $H$ restricted to the normal space of the orbit
and extended by zero on the tangent space. Then
$$
                    \Pi q_H=q_{H_\perp}+o_{L^2}(h).          \tag{1}
$$
Here and below principal means the open full-measure orbit type
of the compact action, by the principal orbit type theorem.

For details, at each fixed principal point the orbit projection is
locally a submersion. Take local coordinates $(u,v)$ with $u$ a
coordinate on the quotient and derivative at $a$ equal to the
horizontal and vertical orthogonal splitting. In these coordinates
divided by $\sqrt h$, the endpoint density converges in $L^1$
with polynomial weights to the product $N(0,4I)$ by the heat
kernel expansion and Gaussian tails. The difference of the two
quadratics in (1), divided by $h$, tends to a polynomial whose
conditional mean given the first Gaussian coordinate block is zero.
Indeed the vertical trace is subtracted and the mixed term is odd
in the vertical variables. Consequently its conditional mean given
the orbit tends to zero in $L^1$. To see this, test against any
orbit function bounded by one. Inside the chart this is a bounded
function of the scaled $u$ alone, so the limiting integral vanishes
uniformly over tests by weighted $L^1$ convergence. Outside the
chart the contribution tends to zero. Uniform fourth moments upgrade
this to $L^2$. Also $q_{H_\perp}/h$ differs in $L^2$ by $o(1)$ from
an orbit function, using the same horizontal quadratic in scaled
$u$ with a quotient cutoff. The region outside the original chart
has exponentially small probability at fixed $a$. Projection now
gives (1). Uniform conditional second moment bounds for the original
scaled quadratics and contraction allow dominated convergence in
$a$, without any uniform lower bound on the quotient chart radius.

For invariant $f$, $(I-2M')g=\Pi(I-2M)g$. Equation (1) and the
upstairs calculation give $M'\Pi q_H=\Pi q_H/4+o_{L^2}(h)$.
Hence on the quotient too
$$
 B_5\le B_4=o(h^2),\qquad
 (D/2-Q_{p_j})/(2h^2)\longrightarrow\|Lf\|^2 .
$$
This removes the Hessian subtraction in E33.

## 2. Uniformity over the spectral supremum

Fix $K\ge0$ with $\operatorname{Ric}+\nabla^2 V\ge-K$.
The one-sided estimate of independent note 06 §§B1–B2 gives
$M\le b_h I$ on centered fibers, $b_h=(1+e^{-2Kh})^{-1}$.
Indeed the local Poincaré and reverse local Poincaré bounds have
constants $(e^{2Kh}-1)/K$ and $K/(1-e^{-2Kh})$ respectively,
with continuous limits at zero. These follow by integrating the
gradient estimate for the heat semigroup in the variance formula.
Applying them in succession to $P f$ and $f$ gives
$\operatorname{Var}(Pf(X)\mid a)\le e^{2Kh}E[\operatorname{Var}(f(Y)\mid X)\mid a]$.
Total variance gives the assertion. Compression preserves it.

For small $h$, $b_h\le0.60$ and so $B_j\le B_2/3$ for $j=4,5$.
Using $u^2\le b_h u$ on these fibers and $N_1\le D/2$ gives
$$
 B_2\le \tfrac12 L_0+(b_h-\tfrac12)N_1
       \le \tfrac12 L_0+KhD/4 .
$$
Split centered $f$ into spectral parts with generator energies
at most $\Lambda$ and above $\Lambda$. On the finite low subspace
the errors are uniformly $o(h)D$ by §1, smoothness of eigenfunctions,
finite dimensionality and $D\ge(1-e^{-4h\lambda})\|f\|^2$.
On the high subspace
$$
   L_0-2B_j\ge\tfrac23 L_0-KhD/6
      \ge\big[\tfrac13\tanh(h\Lambda)-Kh/6\big]D .
$$
Choose a fixed $\Lambda$ with $\Lambda/3-K/6>\lambda/2$.
The two parts are orthogonal for $L_0,D$, while $B_j$ of their
sum is at most twice the sum of the separate errors. The low
contribution to the margin is at least
$(\tfrac12\tanh(h\lambda)-o(h))D$ on that part. This proves
the claimed upper bound on $T_{p_j}$, and $T_{p_j}\ge c_1$
gives the reverse asymptotic.

**Where the proof spends uniformity.** Both the energy cutoff and
the low-space error depend on the system. In particular the argument
uses compactness of a fixed low spectral subspace and supplies no
control of its dimension, derivatives or quotient geometry along
an increasing sequence of lattices. It recovers an existing gap
in small time. A physical lower bound for that gap remains open.

## 3. Strict separation on a smooth double well

Take the circle with $V=-2\cos(2x)$ and optionally identify
$x$ with $-x$. E32's two-redraw criterion fails for **every**
sufficiently short stride, while both E38 estimates converge to
the true positive gap.

Indeed take a periodic primitive with $f'=e^V\sin x$. It exists
by oddness of the derivative and is reflection invariant. Then
$Lf=e^V\cos x$ and $f''=e^V\cos x(1+8\sin^2 x)$. Consequently
$$
 \frac{\|f''\|_\pi^2}{\|Lf\|_\pi^2}
 =\frac{\int e^V\cos^2 x(1+8\sin^2 x)^2\,dx}
        {\int e^V\cos^2 x\,dx}\ge13 .
$$
Both $e^V$ and the squared factor increase with $\sin^2 x$,
so removing $e^V$ lowers the mean by the covariance inequality.
Under normalized $\cos^2 x\,dx$ the first two moments of
$\sin^2 x$ are $1/4$ and $1/8$. Thus the E33 limit
$\|Lf\|^2-\|f''\|^2/4$ is strictly negative. On reflection orbits
the leading term is unchanged by (1) since the vertical tangent
space is zero at principal points. This proves $N_2>D/4$ on
one reading, which suffices for failure.

For comparison [the script](check_four_redraws.py) uses a periodic
grid of spacing $d=2\pi/n$ with nearest-neighbor rates
$\exp((V_i-V_j)/2)/d^2$, exponentiates its generator and projects
onto reflection orbits. All generalized eigenvalues enter the
supremum. At $n=480$ the floating-point mass estimates are

| Step | E32 | Four | Five | Direct grid gap |
|---:|---:|---:|---:|---:|
| .0025 | 0 | .054952 | .066513 | .081991 |
| .00125 | 0 | .068307 | .074125 | .081991 |
| .000625 | 0 | .074755 | .077811 | .081991 |

The grid is a diagnostic. At fixed $n$ the small-step process
is a jump chain and the theorem does not apply to that limit.
For example at $n=160$ the fifth estimate drops from .07032 to
.06188 over the final halving. The proof above uses the diffusion
directly and does not interchange these limits.
