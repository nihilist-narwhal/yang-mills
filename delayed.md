# The size signal has memory on its own decay scale

[Physical sum rule](memory.md) · [One-site transfer](valley.md) · [Checks](check_size.py)

**Scope.** Return to the one-site SU(2) transfer of [valley.md](valley.md)
with a fixed graph having no isolated vertices. The reading
is $A=|v_1|^2$, centered and divided by its standard deviation.
Its scalar inverse covariance has positive jump weights $J_n$
as in [memory §2](memory.md). A nonvanishing fraction of a
particular weighted sum comes from lags of order at least
$\beta^{1/3}$. Even as the system goes to weak coupling, keeping
only a fixed number of lags misses that fraction. This is a
statement about the single reading. The full transfer chain
is Markov throughout.

## 1. A lower bound that avoids extracting tiny Fourier coefficients

Set $h=\beta^{-1/3}$ and let $g_\beta$ be the log spectral
gap in the conjugation-invariant, center-even sector. Write
$C_n$ for the normalized correlations of the reading and define
for $0<t<1$
$$
 S_\beta(t)=2\sum_{n\ge1}J_n(\cosh(tg_\beta n)-1)
 =K(0)-\frac{1}{1+2\sum_{n\ge1}C_n\cosh(tg_\beta n)}.       \tag{1}
$$
This follows by summing the geometric series in [memory (1)](memory.md).
Here $K(0)$ means zero **frequency**, distinct from the time
coefficient $k_0$. For $0<t_1<t_2<1$ and $c>0$, the fraction
of $S_\beta(t_2)$ from $n g_\beta>c$ is at least
$$
 1-\left(\frac{\sinh(t_2 c/2)}{\sinh(t_1 c/2)}\right)^2
                       \frac{S_\beta(t_1)}{S_\beta(t_2)} .      \tag{2}
$$
Indeed the ratio of the two weights on the shorter lags
is increasing in $n$ because $x\coth x$ increases. The
inequality needs no fit to the long tail of $J_n$.

## 2. Why some fixed positive fraction survives

Let $\Delta=E_1-E_0>0$ for the matrix oscillator of
[valley §3](valley.md). In the vector
$(|x_1|^2-\langle |x_1|^2\rangle)U_0$ normalized to one,
let $X$ have the spectral law of $H-E_0$. Thus $X\ge\Delta$.
For fixed $t<1$ the limit is
$$
 \lim_{\beta\to\infty}S_\beta(t)/h =
 D(t^2\Delta^2),\qquad
 D(y)=\frac1{2F(0)}-\frac1{2F(y)},\quad
 F(y)=E\frac{X}{X^2-y}.
$$
Indeed $g_\beta/h\to\Delta$ and
$C_{\lfloor u/h\rfloor}\to E e^{-uX}$. In the Riemann sum
for $h$ times the denominator in (1), $C_n\le e^{-ng_\beta}$
provides integrable domination even with the hyperbolic cosine.
The limit is $2F(t^2\Delta^2)$. The same calculation at zero
gives the first term.

**There must be more than one energy.** Otherwise this centered
size vector is an eigenvector at energy $\lambda>0$. With
$m=\langle |x_1|^2\rangle$, commuting the oscillator through the
polynomial gives the pointwise identity
$$
 -3 U_0-2x_1\cdot\nabla_1 U_0
       =\lambda(|x_1|^2-m)U_0 .
$$
The ground state is smooth and positive by elliptic regularity
and positivity. At $x_1=0$ this forces $\lambda m=3$.
Integration on rays then gives
$U_0=e^{-\lambda |x_1|^2/4}U_0(0,x_2,\ldots)$.
Substitution in the ground state equation would require the
quadratic term in $x_1$ from the kinetic part to cancel the
couplings $2a_{1j}|x_1\times x_j|^2$ for all other coordinates.
At all $x_j=0$ those couplings vanish but the kinetic quadratic
term does not. This is impossible.

It follows that $D$ is strictly convex on $0\le y<\Delta^2$.
Indeed $F F''>2(F')^2$ by strict Cauchy–Schwarz with measure
$X/(X^2-y)$ times the spectral probability and variable
$1/(X^2-y)$. Since $D(0)=0$, the limiting ratio
$S_\beta(t_2)/S_\beta(t_1)$ is strictly larger than
$(t_2/t_1)^2$. The factor in (2) tends to $(t_2/t_1)^2$ as
$c\downarrow0$. Hence for any such fixed pair of tilts there
exist $c,\epsilon>0$ such that, for all sufficiently large
$\beta$, at least $\epsilon$ of $S_\beta(t_2)$ comes from
$n>c/g_\beta$. In particular this beats any cutoff
$o(\beta^{1/3})$. Neither constant is claimed uniform over
graphs or volumes.

## 3. Two-loop calculation

Use the same basis and two resolutions as [check_valley.py](check_valley.py).
In the numerical truncations the size reading has nonzero
overlap with the first excited eigenspace. This makes its
weighted sum at the spectral edge equal to $K(0)$ by monotone
convergence in (1). Keep that zero-frequency value fixed and
discard $J_{n\ge2}$. The resulting estimate
$\operatorname{arcosh}(1+K(0)/(2J_1))$ overestimates the rate.
The final column instead uses (2) with $t_1=0.4,t_2=0.8,c=0.5$.

| $\beta$ | Even gap | First-lag estimate | Fraction beyond lag one at edge | Lower bound from (2) |
|---:|---:|---:|---:|---:|
| 4 | 0.763199 | 0.864270 | 0.23071 | 0.06054 |
| 16 | 0.541420 | 0.646191 | 0.30518 | 0.05474 |
| 64 | 0.439942 | 0.490130 | 0.19742 | 0.02942 |
| 256 | 0.297123 | 0.331025 | 0.19577 | 0.02485 |
| 1024 | 0.192383 | 0.214798 | 0.19843 | 0.02312 |

[check_size.py](check_size.py) sums the positive-time correlations
using the transfer matrix, with the numerical spectral gap
setting the lag cutoff. It obtains $J_1$ from a Fourier grid.
All entries, including the lower bounds, are numerical estimates
in a truncation. The existence argument in §2 does not depend
on them. In particular a 19.8% share of the edge sum is not a
19.8% share of the ordinary variance.

**Research consequence.** To close an effective evolution for
the size reading one needs to control its delayed response or
retain more state. A specific next comparison would keep both
loop sizes and their relative angle, then eliminate them one at
a time. The useful question is which elimination produces the
long time scale in (2).
