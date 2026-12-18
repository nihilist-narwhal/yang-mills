# E48. A high-temperature square doubling bound for the Klein twist

[E47 setup and opposite sign](E47-klein.md) · [Exact arithmetic](check_klein_exact.py) · [Monte Carlo driver](check_klein.py) · [Sampler](check_klein.cpp)

**Theorem.** In the two-dimensional nearest-neighbor O(3) model
with E47's two orthogonal half-turns, every integer $L\ge2$ and
$0<\beta\le1/2$ satisfy
$$
                1-r_{2L}<\tfrac12(1-r_L).                    \tag{1}
$$
The proof counts windings in a **single periodic ensemble** and
has no separate extensive free-energy estimates. This is a
high-temperature result. It does not cover the low-temperature
crossover, and the same inequality at arbitrary coupling is false.

## 1. Loop signs

Drop the scalar bond normalization. Expand each exponential in
powers of $\beta\,\sigma_x\cdot\sigma_y$. Give the $n_e$ copies
of each edge distinct labels and include $\beta^{n_e}/n_e!$.
At a vertex of degree $2m$ pair the half-edges using the sphere
moment formula. Each pairing carries weight
$1/[3\cdot5\cdots(2m+1)]$ and identifies the paired colors.
Odd degrees vanish. Each resulting unrooted loop contributes
a factor three on the untwisted torus. These nonnegative weights
normalized by the periodic partition function define $E$ below.

With a twist each loop factor becomes the trace of its holonomy.
The matrices commute and their three nonidentity products have
trace $-1$. Let $X$ count loops of winding parity (odd, even)
in the first and second axes respectively, and $Y$ count all loops
of odd second winding, including (odd, odd). With $z=-1/3$,
$$
        1-r_L=\frac{E[z^Y(1-z^X)]}{E[z^Y]}.                  \tag{2}
$$
Although the denominator is positive by its spin representation,
the numerator integrand can change sign. A loop odd in both axes
is in $Y$ only, since its trace is the same in the two ensembles.

## 2. Marked loops

Set $t=\beta/3$. Let $W_j(L)$ count nearest-neighbor walks of
length $j$ from a fixed site back to itself with odd first winding
and any second winding. Use distinct directed steps even for
period two. Define
$$
              S_L=\sum_{j\ge1}\frac{L^2}{2j}W_j(L)t^j .
$$
Let $J\le X$ count straight length-$L$ horizontal loops.
We use the bounds
$$
 \begin{aligned}
 EX,\ EY&\le3S_L,\quad E[XY]\le9 S_L^2,\\
 E[J(X-1)]&\le9L t^L S_L,\qquad
 EJ\ge3L(6\beta/25)^L .
 \end{aligned}
$$
In the last line the base is $0.24\beta$, or $(3/25)(2\beta)$.

Here are the counting details. Mark a loop, root it at one of
its steps and orient it. On deletion its remaining configuration
has the original periodic weights. In reverse, for a specified
rooted walk the assignments of new distinct edge labels cancel
the ratios of edge factorials, and the successive half-edge
pairings along the walk are prescribed. A new visit at a vertex
of prior degree $2m$ costs $1/(3+2m)$, with $m$ incremented
at repeat visits. Thus the multiplier is at most $3t^j$.
Divide the rooted oriented count by $2j$. This remains correct
for repeated geometric steps because the edge copies are labelled.
Marking two distinct loops in order gives the product upper
bound even for shared vertices. Straight loops have total walk
weight $Lt^L$. The families $X,Y$ are disjoint. These facts
prove the upper estimates.

For a straight loop there are no repeat vertices, so insertion
on one row gives exactly
$$
            EJ=3Lt^L E\prod_{v\text{ in row}}\frac3{3+2m_v}.
$$
By Jensen for the exponential and concavity of the log, the
expectation is at least $(1+2E m_v/3)^{-L}$. Differentiating
the expansion in a single bond coupling gives
$E n_e=\beta\langle\sigma_x\cdot\sigma_y\rangle$. The
conditional mean of a spin given its neighbors has length at
most $\coth(4\beta)-1/(4\beta)$ by direct integration against
the spherical exponential. This increasing function of $\beta$
is at most $\coth 2-1/2<7/12$ here. Consequently
$E m_v\le 2\beta(7/12)$, so $1+2E m_v/3\le25/18$.
This yields the stated lower bound.

## 3. Comparing the sizes

Write $a=4/3$. For integer $k\ge0$, $0\le1-z^k\le ak$.
Moreover $1-z^X\ge aJ-aJ(X-1)$, by checking $X=0,1$ and
using nonnegativity when $X\ge2$. Thus from (2), using
$0<E z^Y\le1$ and nonnegativity of the numerator by E47,
$$
 \begin{aligned}
 1-r_L&\ge4L[(3/25)(2\beta)]^L-12Lt^L S_L-16S_L^2,\\
 1-r_{2L}&\le\frac{4 S_{2L}}{1-4 S_{2L}}\qquad(4S_{2L}<1).
 \end{aligned}                                                \tag{3}
$$
In particular it suffices for $L\ge3$ to check at $\beta=1/2$
that
$$
 \frac{12L(1/6)^L S_L+16S_L^2+8 S_{2L}/(1-4S_{2L})}
      {4L(3/25)^L}<1 .                                        \tag{4}
$$
Each cost in the numerator scales down by at least a factor
$(2\beta)^{2L}$ on lowering $\beta$, since all walks wind.
The positive lower term only scales by $(2\beta)^L$.

For $3\le L\le7$ the [exact script](check_klein_exact.py) counts
walks through length 96 by the two independent signed coordinates
$x+y,x-y$ of the lifted walk. It bounds the rest by $4^j$ at
length $j$, summed geometrically. Upper bounds on (4), rounded
up, are $.921,.432,.215,.112,.060$ respectively.

For the infinite tail, with $t=1/6$,
$$
 S_L=\sum_{j=0}^{L-1}\operatorname{atanh}(\rho_j^L),
 \quad
 \rho_j=\exp[-\operatorname{arcosh}(3-\cos(2\pi j/L))].
$$
Indeed if $A_0,A_\pi$ are the periodic and horizontally
antiperiodic adjacency matrices, the log determinant of
$I-tA_\pi$ minus that of $I-tA_0$ equals $4S_L$ by the
trace expansion (absolutely convergent). For fixed vertical
frequency, the eigenvalue factors are proportional to
$1-2\rho_j\cos k+\rho_j^2$. Multiplying them over the horizontal
roots of $+1$ or $-1$ gives $(1\mp\rho_j^L)^2$ up to the same
constant. This proves the formula.

Since $\rho_j\le2-\sqrt3<.27$, $S_L\le1.01 L(.27)^L$ for
$L\ge8$. Inserting this estimate in (4) gives less than $.691$
at 8. The three terms decrease thereafter. The first scales as
$L(.27/(6\cdot .12))^L$, the second as $L(.27^2/.12)^L$,
and the third as $(.27^2/.12)^L$ times a decreasing denominator
correction. This proves (1) except at $L=2$.

## 4. A certified check on the 2 by 2 table

Write $F(v)=\sinh(2\beta\sqrt v)/(2\beta\sqrt v)$ with $F(0)=1$.
On the checkerboard of a $2\times2$ torus integrate out the
two black spins. Each repeated twisted bond pair in the
horizontal direction retains twice the first component, and
the vertical one twice the second. With independent uniform
white spins $B,C$, $x=B_2,\ y=C_2$, the remaining integrals are
$$
 \begin{aligned}
 Z_D &= E[F(B_1^2+C_2^2) F(C_1^2+B_2^2)],\\
 Z_S &= E[F(1+x^2+2xy) F(1+y^2+2xy)],\qquad r_2=Z_D/Z_S .
 \end{aligned}
$$
Both use the exponential dot-product convention, with the
common scalar removed. Each argument is in $[0,4]$.
Expand $F$ through degree 18. The first omitted term evaluated
at 4 times a geometric remainder factor bounds its tail. All
moments are rational by the spherical pairing formula. The
[script](check_klein_exact.py) gives the following strict
intervals. Each entry is a lower endpoint, with upper endpoint
obtained by adding $10^{-10}$.

| $\beta$ | Lower endpoint | Neon report 5 |
|---:|---:|---:|
| .5 | .7965510366 | .7992 |
| .8 | .5503694440 | .5504 |
| 1 | .3881628578 | .3867 |
| 1.5 | .1168255459 | .1168 |
| 2 | .0250076893 | .02501 |

Two entries disagree beyond rounding under the stated convention.
The transfer script behind that table was unavailable for diagnosis.

For (1) use the same exact calculation to bound $Z_S(1/2)<1.57$
and $Z_D(1/2)<1+2/9+.022$. Their first terms are
$1+(16/9)\beta^2$ and $1+(8/9)\beta^2$ respectively. All
coefficients are nonnegative and only even powers occur.
Thus $1-r_2\ge[(8/9)-4(.022)]\beta^2/1.57>\beta^2/2$
throughout the interval. On the other hand (3) and the rational
walk estimate give $1-r_4<.03(2\beta)^4\le.12\beta^2$.
This completes the proof.

## 5. Where the sign flips numerically

For the first square doubling the following independent
continuous-spin experiment uses (3) of **E47**. Here $u=r(2,4)$
and $P=Z_{I,h}(4,4)/Z_{I,h}(2,4)^2$. The final column is the
mean log ratio with its estimated standard error across runs.

| $\beta$ | $u$ | $P$ | $r_4$ | $\log(r_4/r_2)$ |
|---:|---:|---:|---:|---:|
| .5 | .6423 | .5244 | .9848 | $.2121\pm.0008$ |
| .8 | .3313 | .2224 | .8794 | $.4687\pm.0010$ |
| 1 | .1879 | .1246 | .7041 | $.5954\pm.0016$ |
| 1.5 | .03664 | .05410 | .1721 | $.3872\pm.0023$ |
| 1.7 | .01809 | .04918 | .07344 | $.1214\pm.0017$ |
| 1.8 | .01263 | .04785 | .04611 | $-.0345\pm.0035$ |
| 2 | .00604 | .04755 | .01738 | $-.3642\pm.0028$ |

The [sampler](check_klein.cpp) integrates the log derivative as
the seam coupling changes linearly from $I$ to $g$. For $P$
it rewires two $2\times4$ tori into one $4\times4$ torus, keeping
the vertical twist on both. Spins use the continuous spherical
heat bath, a field reflection sweep and adjacent exchanges of
replicas along the interpolation. The [driver](check_klein.py)
uses 20 Gauss–Legendre nodes and eight independent seeds, each
with 3200 warm-up sweeps followed by 16000 measurements per
node. Ratio columns exponentiate the means of log estimates.
The estimates do not include quadrature or mixing bias.
The driver also reconstructs the threshold and odd purity of
E47 (4) from the same measurements. The two sides of this diagnostic
share data.

~~~sh
python3 -B -W error check_klein_exact.py
g++ -std=c++17 -Wall -Wextra -Werror -O3 check_klein.cpp -o /tmp/ym_klein
OPENBLAS_NUM_THREADS=1 python3 -B -W error check_klein.py /tmp/ym_klein 20 16000 8 .5 .8 1 1.5 1.7 1.8 2
~~~

The data suggest a reversal already near $\beta=1.8$ at this
size. The rigorous reversal in E47 is a large-$\beta$ statement.
Neither the samples nor (1) justify extrapolation to the
infinite-volume low-temperature phase.
