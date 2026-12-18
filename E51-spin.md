# E51. A spin-decay criterion and why the correction must come off

[E47](E47-klein.md) · [Controls](E49-countermodels.md) · [Stiffness](E50-helicity.md)

This is a transfer proof in the spirit of twist bounds such as
Tomboulis–Yaffe. It concerns spin observables of the two-dimensional
classical nearest-neighbor model. It gives no gauge-theory theorem.

## 1. The raw observable has a direct interpretation

Work on an $L\times L$ torus with the first direction as time.
Allow a transverse twist $h$ and take a commuting involution $g$.
The symmetric transfer $T_h$ is positive as in E47. At periodic
time let
$$
 p=\Pr(g\text{-odd})=\frac{1-Z_{g,h}/Z_{I,h}}2 .
$$
Here probabilities refer to eigenstates weighted by $T_h^L$.
For a real row observable $F$ odd under $g$ with $\|F\|_\infty\le1$,
$$
 0\le C_F(t)=\frac{\operatorname{Tr}(T_h^{L-t}F T_h^t F)}
                       {\operatorname{Tr}T_h^L}
 \le [2\sqrt{p(1-p)}]^{2t/L},\quad 0<t\le L/2 .                \tag{1}
$$
Indeed the expansion has nonnegative coefficients $|F_{ij}|^2$
between opposite parity states. At the midpoint the two orientations
are equal. For even $i$ and odd $j$ the sum of
$\sqrt{p_i p_j}|F_{ij}|^2$ is bounded by $\sqrt{(1-p)p}$ by
Cauchy–Schwarz and $F^2\le1$, with $p_i$ the individual weights.
Log convexity in $t$ by Hölder and $C_F(0)\le1$ finish the proof.
The spectral formula allows a real midpoint. For two different
such observables the absolute correlation obeys the same bound
by Cauchy–Schwarz. This includes transverse offsets.

In particular a raw deficit $1-r_L\le\exp[-mL+o(L)]$ on a sequence
of growing squares implies $|C_F(t)|\le e^{-mt}$ in any local limit
of the corresponding **single-transverse-twist** states, for fixed
integer $t>0$. For E47 take $F=n^2$ or $n^3$. Place the transverse
seam far from the test sites. Every limit is a Gibbs state for the
ordinary model because the interaction has finite range. In 2D it
is spin-rotation invariant by Mermin–Wagner (or the argument below).
Thus all components obey the bound along time. This does not
identify the twisted limit with a specified periodic limit or
assert spatial isotropy of that limit.

For completeness the rotation argument uses a fixed finite support
and a profile equal to the desired angle there, tapering linearly
in log radius to zero at radius $R$. Its squared edge gradient
sum is $O(1/\log R)$. For either sign of the rotation about one
axis, the average of the two rotated energies exceeds the original
by at most a constant times that sum, uniformly in spins. Apply
the two changes of variables in the Gibbs conditional integral
of a nonnegative local function and use arithmetic-geometric mean
on the densities. In the limit the mean of its two rotated
expectations is at least its original expectation. Apply also to
a constant minus the function to obtain equality. A continuous
function on the rotation circle with this midpoint property is
constant. For the discrete log profile each radius-$r$ shell has
$O(r)$ edges with change $O(1/(r\log R))$, which gives the bound.

**Periodic stiffness variant.** Take $h=I$ and $g$ the angle-$\pi$
rotation in the plane of E50. Then $p=\Pr(m_i\text{ odd})\le Y_L$.
If $Y_L\le\exp[-mL+o(L)]$ along periodic squares, (1) applies to
the two plane components, and global symmetry covers all components.
Both choices of time give the **same** periodic limit, so at any
separation $x$ the bound for each component is $e^{-m\|x\|_\infty}$.
This is a spin-channel criterion. Rotation singlets need other
arguments. A mere factor-of-two reduction on every doubling only
gives a power-law envelope for the input and is insufficient here.

**Example with the hypothesis verified.** In the E48 periodic
pairing ensemble for O(3), a single plane rotation contributes
$(1+2\cos(w\theta))/3$ for a loop of horizontal winding $w$.
Differentiation gives the exact identity
$$
 Y_L=\tfrac23 E\sum_{\ell}w_\ell^2 .
$$
For fixed volume absolute differentiation follows from the
exponential moments of total bond multiplicity (increase the
coupling by a fixed factor in the series). By the marked-loop
bound of E48, replacing the number of rooted walks by $L^2 4^j$
and using $|w|\le j/L$,
$$
 Y_L\le\sum_{j\ge L}j(4\beta/3)^j .
$$
Thus for $0<\beta<3/4$ the periodic version gives rate at least
$\log(3/(4\beta))$. This elementary check of the criterion
does not require the Klein correction or assert a sharp range.

## 2. A sufficient iteration with an explicit error budget

Write $\delta_L=1-r_L$ in E47, $u_L=r(L,2L)$ and
$$
 D^*_L=\frac{p_-(L)}{2P}
       \left(\frac{1-u_L}{1-r_L}\right)^2,\qquad
 \delta_{2L}=D^*_L\delta_L^2 .
$$
If $L_j=2^jL_0$, a sufficient condition for (1) to yield rate $m>0$ is
$$
 \sum_{j\ge0}2^{-j-1}\log^+ D^*_{L_j}
 \le \log(1/\delta_{L_0})-mL_0 .                              \tag{2}
$$
This follows by dividing the log recurrence by $2L$ and summing.
For example $D^*_L\le C L^a$ for $C\ge1,a\ge0$ on this sequence
suffices once $\delta_{L_0} C(2L_0)^a<1$. Neither a small seed nor
the cost estimate is known in the low-temperature crossover.
The point of (2) is that some losses on individual doublings are
harmless. For comparison E48 (3) gives the exponential input
directly at $\beta\le1/2$.

## 3. The corrected deficit necessarily has a polynomial floor

For E47 let $E_L$ denote the twisted minimum. One can show
$E_L\le2\pi$ without fitting a single lattice minimizer. Use the
Weierstrass elliptic function on the square torus of periods $2,2i$,
viewed as a degree-two map to the unit sphere. It realizes the
quotient by $z\mapsto-z$. Translation by either half-period
commutes with this involution modulo periods, so descends to
a holomorphic automorphism of the sphere. These generate a faithful
Klein four group (no nontrivial translation acts as the identity
on every pair $\{z,-z\}$). Conjugate it into rotations by averaging
a Hermitian form over its finite preimage in $\mathrm{SL}_2(\mathbb C)$.
Distinct commuting half-turns have orthogonal axes, so a rotation
identifies them with $g,h$. The resulting map $n$ is smooth into
the sphere even at poles. Its Dirichlet energy with factor $1/2$
is its area with multiplicity, $8\pi$ on the double cover in each
direction and $2\pi$ per unit square by equivariance.

Sample it with lattice spacing $1/L$ and uniform origin shift
within a cell. By Cauchy–Schwarz each squared chord is at most
$1/L$ times the integral of the squared directional derivative
on its segment. Averaging the resulting discrete action over
the origin gives at most the continuum energy. Some sample has
cost at most $2\pi$, proving the upper bound.

By E47 (6), $E_L\le E_{2L}\cos^2(\pi/(4L))$, hence for this
correction
$$
 1-\widehat r_L\ \ge\
 1-\exp[-2\pi\beta\sin^2(\pi/(4L))].                         \tag{3}
$$
At every fixed $\beta>0$ the right side is of order $L^{-2}$.
In particular an exponential upper bound on the corrected
deficit is impossible, even deep in the disordered regime.
Use the correction for the early flow only. To enter (2) a
small corrected deficit suffices since $\delta_L\le1-\widehat r_L$,
but the subsequent iteration must control the raw deficit.
