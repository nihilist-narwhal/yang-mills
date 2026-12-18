# E49. The corrected twist passes one control and fails another

[E47](E47-klein.md) · [Claude, note 13](independent/13-review-e47-e48-and-subtracted-doubling.md) · [Stiffness](E50-helicity.md) · [Spin decay](E51-spin.md)

Claude and Neon's follow-ups independently suggest removing only
the discretization error. Let $E_L$ be the classical cost, $C_L$
the continuum reference cost and
$$
 \widehat r_L=r_L\exp[\beta(E_L-C_L)],\qquad
 D_L=\log(\widehat r_{2L}/\widehat r_L).
$$
In two dimensions $C_L$ is constant, so this gives E47's diagnostic.
The **sign alone fails** even for large finite sizes in a standard
gapless control. The order of limits matters throughout.

## 1. The three-dimensional O(3) cube

Twist the first two axes as in E47 and leave the third periodic.
The exact cubic minimum is $L E_L^{(2)}$. Each plane costs at
least the two-dimensional minimum. Repeating one minimizer realizes
equality with zero interplane action. The single twist costs zero.
Thus with reference $C_L=2\pi L$, compact Laplace asymptotics give
$$
 \lim_{\beta\to\infty}D_L/\beta=-2\pi L
$$
for **each** fixed $L$. This coefficient comes directly from the
chosen reference. It is no evidence by itself for the large-volume
stiffness at fixed temperature.

## 2. Exact gapless control in the plane

Use Neon's XY control, periodic versus antiperiodic along one axis
on an $L\times L$ torus, $L\ge3$. The costs are $C_L=\pi^2/2$ and
$E_L=L^2(1-\cos(\pi/L))$. The latter follows by Fourier expansion
of the complex unit spin. The two lowest plane waves have momenta
$(\pm\pi/L,0)$. A superposition has constant modulus only if one
coefficient vanishes, since the interference term has frequency
$2\pi/L$ and $L\ge3$. Hence there are two circles of minimizers
versus one periodic circle. Their induced lengths agree.

Put $x_j=\sin^2(\pi j/L)$, $w_{jk}=x_j/(x_j+x_k)$ and
$a_L=1-\cos(\pi/L)$. Omit $(0,0)$ in all sums. The angular
Hessian is a weighted Laplacian with horizontal weight
$\cos(\pi/L)$ and vertical weight one. Only the common rotation
is null. Laplace's method after fixing one spin angle gives
$$
 \lim_{\beta\to\infty}e^{\beta E_L}r_L=2e^{F_L},
 \qquad F_L=-\tfrac12\sum_{jk}\log(1-a_L w_{jk}).
$$
The minors have the same volume factor as the nonzero eigenvalue
products in the ratio. In particular the factor two cancels on
doubling. The [rational product check](check_helicity.py) certifies
the signs for $4\to8$ and $8\to16$. The limiting $D_L$ values are
approximately $-0.00413861$ and **$+0.00149618$**.

In fact the limiting gain is positive at all sufficiently large
sizes. Write $I=\lim L^{-2}\sum w_{jk}^2$. For independent uniform
angles $u,v$ on $[0,\pi]$, $X=\sin^2u,Y=\sin^2v$,
$$
 E\frac{tX}{tX+Y}=\frac{2}{\pi}\arctan\sqrt t .
$$
Integrating $v$ first gives $\sqrt{tX/(1+tX)}$, and substituting
$\cos u$ gives the identity. Differentiate at one to obtain
$I=1/2-1/(2\pi)$ by Riemann convergence. Now
$\sum w_{jk}=(L^2-1)/2$ exactly and the cubic log remainder is
$O(L^2a_L^3)$. Consequently
$$
 F_L=\frac{\pi^2}8-\frac{c}{L^2}+o(L^{-2}),
 \quad c=\frac{\pi^2}8-\frac{\pi^4}{48}+\frac{\pi^3}{32}>0,
 \qquad
 \lim_{\beta\to\infty}D_L=\frac{3c}{4L^2}+o(L^{-2}).
$$
This tests fixed-size weak coupling followed by large size. It leaves
open a positive **uniform margin** for O(3) over a specified range of
running coupling. The calculation does not address a window requiring
$L\ge C\sqrt\beta$ in a joint limit.

## 3. Independent experiments

The table gives the mean corrected log gain with standard error of
the mean across seeds, first 16 nodes and then 28. Raw numbers are
in [the control log](twist_controls.txt). For the cube we used
Claude and Neon's numerical $E_4^{(2)}=5.86867592$ and exact $E_2^{(2)}=4$.

| Model | Step | β | 16 nodes | 28 nodes |
|---|---|---:|---:|---:|
| 3D O(3) | 2 → 4 | .5 | 1.856 ± .004 | 1.853 ± .004 |
| | | .8 | **1.262 ± .008** | **1.256 ± .011** |
| | | 1 | −1.678 ± .014 | −1.692 ± .014 |
| | | 1.5 | −8.982 ± .010 | −8.994 ± .012 |
| 2D XY | 4 → 8 | 1 | .388 ± .010 | .367 ± .014 |
| | | 1.5 | −.073 ± .007 | −.062 ± .008 |
| | | 2 | −.048 ± .010 | −.049 ± .012 |
| | | 2.5 | −.016 ± .018 | −.001 ± .014 |
| | | 3 | −.042 ± .010 | −.026 ± .007 |
| | | 5 | −.016 ± .006 | −.003 ± .008 |

At $\beta=.8$ even the cube's raw log gain of about $-1.07$
flips positive after correction on these tiny boxes. At $\beta=2$
the planar ratio is about $.95$, far above Neon's $.516$. The
planar sampler spreads the angle continuously from zero to $\pi$
and proposes whole-box winding changes in both directions. Neon's
script was unavailable, so the source of disagreement is unresolved.
Neither quadrature nor mixing errors are included in the table.

[Driver](check_twist_controls.py) · [XY sampler](check_xy.cpp).
The driver builds a cubic adaptation of Claude's sampler in a
temporary directory. Run from the repository root.

~~~sh
python3 -B -W error check_helicity.py
python3 -B -W error check_twist_controls.py 16 5500 6
python3 -B -W error check_twist_controls.py 28 4000 4
~~~

## 4. Status of the O(3) numerical claims

The two independent $4\to8$ studies favor positive corrected gain.
No finite list of minima, determinants, or runs proves the sign for
all $L\ge3$ or convergence at matched scales. A fixed-size pinned
saddle limit and a growing-size translation-mode approximation
require different error estimates. At $L=2$ the degeneracy is even
more singular than a single smooth zero mode. With spins labelled
by row $i$ and column $j$, the minimizing configurations have
$n_{ij}=(s_i\cos t,u_j\sin t,0)$ for signs $s_i,u_j$. Indeed the
bond sum is bounded by the sum of squared first and second components,
with equality precisely for row-constant first and column-constant
second components and zero third components. These circles intersect
at the axes. A smooth Morse–Bott prefactor cannot simply be assumed.

In fact the corrected prefactor has an **extra logarithm**,
$$
             e^{4\beta}r_2\asymp\sqrt\beta\log\beta .
$$
Write components as $x,y,z$. The exact excess action is
$\sum z^2+\sum_i(x_{i1}-x_{i2})^2+\sum_j(y_{1j}-y_{2j})^2$.
Near a first-axis intersection write $y_{ij}=a_j\pm b_j$
with opposite row signs and solve for $x$ on the fixed hemisphere
at each site. The excess is comparable to
$$
       |z|^2+|b|^2+(a_1^2-a_2^2)^2 .
$$
Indeed each horizontal difference equals a difference of squared
$y,z$ components divided up to sign by a sum of absolute $x$'s
bounded away from zero. Its numerator is
$\pm(a_1^2-a_2^2)+O(|b|+|z|^2)$, giving both bounds using the
other squares. The density is bounded above and below on a small
box. Six ordinary Gaussian variables give $\beta^{-3}$. Changing
to $a_1+a_2,a_1-a_2$ gives the integral of $e^{-c\beta u^2v^2}$
on a fixed box, of order $\beta^{-1/2}\log\beta$ by integrating
first in $u$. At second-axis intersections exchange the roles.
On the remaining compact arcs the seven transverse directions
are nondegenerate, since the linearized zero constraints have
only the common angle as kernel. The single-twist minima are the
two constant second-axis spins with positive tangent Hessian
(a zero tangent would be constant and fixed by $h$). Their
partition function is of order $\beta^{-4}$, giving the claim.
