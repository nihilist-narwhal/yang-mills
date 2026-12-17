# What do spatial fluctuations add to the cost of alignment?

[One-site calculation](valley.md) · [Map](proof-map.md) · [Finite sums](check_holonomy.py)

**Comparison calculation.** In a static commuting background
on a periodic spatial cube, the transverse Gaussian modes give
a positive free-energy difference for a half-turn of adjoint
holonomy. However, the part from **nonconstant** spatial Fourier
modes is negative for large side $L$. Both differences are
of order $1/L$ per lattice time step. This tests the hypothesis
that every additional mode strengthens the commutator mechanism.
The calculation excludes interactions between the fluctuations.
A static determinant is not a transfer gap.

## 1. The specified quadratic system

Take constant commuting links
$q_i=\exp(\mathbf k\theta_i/(2L))$ for a unit imaginary
quaternion $\mathbf k$ and $\theta\in[-\pi,\pi]^3$. The adjoint
action around cycle $i$ rotates the transverse color plane by
$\theta_i$. For a charged fluctuation represented as one complex
field, the forward covariant difference at Fourier index $k$
has symbol $e^{ip_i}-1$, $p=(2\pi k+\theta)/L$.
Neutral fluctuations cancel from the comparison.

Use the two spatial polarizations orthogonal to this difference
vector. Indeed the flat linearized spatial curl energy is
$|d|^2 |A|^2-|d^* A|^2$ with $d_i=e^{ip_i}-1$, by the squared
exterior product identity. The temporal kinetic energy on these
components has symbol $4\sin^2(t/2)$. At zero spatial momentum
define their energy by continuity, assigning zero oscillator
energy to the free directions. Equivalently introduce a common
positive mass in the determinant, take infinite time first and
then send the mass to zero at each fixed $L$. This convention
does not integrate an interacting spatial zero mode. In
particular the term for $k=0$ is a comparator for the slow
variables, not a second term to add to their full dynamics.

The log determinant per complex polarization per time step is
$$
 \omega(p)=\int_{-\pi}^\pi
 \log(4\sin^2(t/2)+4\textstyle\sum_i\sin^2(p_i/2))
                \,\frac{dt}{2\pi}
 =2\operatorname{arsinh}\sqrt{\textstyle\sum_i\sin^2(p_i/2)} .
$$
Factor the log argument as $e^\omega|1-e^{-\omega+it}|^2$.
The second log averages to zero. The two real charged colors
are already included in the complex determinant. Only the two
polarizations remain as a factor. Thus define
$$
 D_L(\theta)=2\sum_{k\in(\mathbb Z/L)^3}
 [\omega((2\pi k+\theta)/L)-\omega(2\pi k/L)] .
$$
The piece with $k\ne0$ in this fixed constant-link frame is
$D_L^{\ne0}=D_L-2\omega(\theta/L)$. The split depends on the
branch of the background angle. The full answer is periodic.

## 2. Cancellation over the spatial momenta

The exact large-side limit is
$$
 L D_L(\theta)\longrightarrow
 F(\theta)=\frac{2}{\pi^2}\sum_{m\in\mathbb Z^3\setminus\{0\}}
        \frac{1-\cos(m\cdot\theta)}{|m|^4},\qquad
 L D_L^{\ne0}(\theta)\longrightarrow F(\theta)-2|\theta| .
$$
For the proof use Fourier coefficients normalized by
$(2\pi)^{-3}$. Near zero $\omega(p)=|p|+O(|p|^3)$, with the
remainder differentiated $j$ times bounded by $C_j|p|^{3-j}$
through order four by smooth expansion in radius and direction.
Thus on the torus $\Delta^2\omega=-8\pi\delta_0+f$,
$f\in L^1$, since $\Delta |p|=2/|p|$ and the remainder
contributes at most $O(1/|p|)$ with vanishing boundary terms.
Consequently
$$
 |n|^4\widehat\omega(n)=-1/\pi^2+o(1).
$$
Absolute summability permits summing first over the grid.
Only frequencies $n=Lm$ survive. Multiply their coefficients
by $2L^4(e^{im\cdot\theta}-1)$ and use dominated convergence.
The constant-mode term follows from the cusp at zero.

For $\theta=(\pi,0,0)$ only odd $m_1$ contribute, with
$$
 F=\frac4{\pi^2}\sum_{n\text{ odd}}\sum_{b,c\in\mathbb Z}
                 (n^2+b^2+c^2)^{-2}.
$$
The first sum includes negative integers. This is strictly
positive and strictly below $2\pi$. Here is an analytic upper
bound. For $n>0$ use monotonicity on each axis and quadrant
to bound the inner sum by $n^{-4}+\pi n^{-3}+\pi n^{-2}$.
For $n=1$ improve the positive axis sum to
$1/4+\int_1^\infty(1+x^2)^{-2}dx=\pi/8$,
giving $1+3\pi/2$ overall. For both signs of odd $n\ge3$
in absolute value, use the midpoint bound by convexity on
intervals of length two. Their sum is at most
$\int_2^\infty(x^{-4}+\pi x^{-3}+\pi x^{-2})dx
=1/24+5\pi/8$. Thus the double sum before $4/\pi^2$ is
at most $2+3\pi+1/24+5\pi/8<\pi^3/2$.

## 3. Numerical check

| $L$ | $L D_L$ | $2L\omega(\theta/L)$ | $L D_L^{\ne0}$ |
|---:|---:|---:|---:|
| 4 | 3.54327 | 5.98256 | −2.43929 |
| 16 | 3.22319 | 6.26310 | −3.03991 |
| 64 | 3.21125 | 6.28192 | −3.07067 |
| 128 | 3.21067 | 6.28287 | −3.07219 |

[The script](check_holonomy.py) checks the temporal integral,
periodicity of the full shift and the limit by a second Fourier
sum with an explicit tail estimate. The number of sites with
maximum norm $j$ is $24j^2+2$. This gives a tail bound
$4(24/M+2/(3M^3))/\pi^2$ after a cube of radius $M$.
The sign proof above is independent of floating-point summation.

**What remains.** A time-dependent comparison would have to
measure the response at nonzero temporal frequency, including
the induced kinetic term. The static sign does not decide that
response. In a large Wilson box, neither the spatially constant
ansatz nor this quadratic system bounds the law of a collective
mode after conditioning on its exterior.
