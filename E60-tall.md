# E60. Stop-loss comparison on tall rectangles

[Aligned charge](E59-aligned.md) · [Parallel penalty](E55-columns.md) · [Data](aspects.txt) · [Checks](check_aspects.py) · [Cold inequalities](check_tall.py)

Neon's first two proposals improve the conditional comparison.
At fixed even twist length $H\ge8$ and width $H/2$ the limiting
stop-loss cost is below **.050**. It is below .063 at $H=4,6$.
The simulations favor this geometry for the E55 comparison at
larger sizes. There is no theorem here on the joint limit.

## 1. Integrate once before taking the positive part

Write $a=W/H$. Widen from $(H,W)$ to $(H,2W)$, then lengthen
to $(2H,2W)$. With horizontal charges $M,D$ in the first two
boxes, and $Y$ the unnormalized charge variance, the normalized
width gain and parallel loss are
$$
 B_1=\frac{E D^2-2E M^2}{2a},\qquad
 B=\frac{Y(H,2W)-2Y(2H,2W)}{2a}.
$$
The net loss is $B-B_1$. Put $X=D/\sqrt{a\beta}+hG$ and
$Z=\sqrt2 M/\sqrt{a\beta}+hG$ for independent standard normal
noise independent of the charges. Use $h=.5$ throughout the tests.
With $P(t)=\Pr(X>t)-\Pr(Z>t)$ put
$$
 R(t)=E[(X-t)_+]-E[(Z-t)_+]=\int_t^\infty P(x)\,dx.
$$
Symmetry and Fubini give
$$
 B_1=2\beta\int_0^\infty R(t)\,dt
 \le C_{\rm SL}=2\beta\int_0^\infty [R(t)]_+dt
 \le 2\beta\int_0^\infty t[P(t)]_+dt=C_{\rm tail}.
$$
In absolute-value notation both factors $2\beta$ become $\beta$.
Improvement need not be strict. Convex order $X\preceq_{\rm cx}Z$
would force $B_1\le0$, impossible in the fixed-size cold limit.
The objective is to control the **excess**.

Two exact interpretations may help. First, $R$ is even on the
whole line by symmetry and zero means. Additional independent
Gaussian noise convolves $R$ with its density, hence can only
lower $C_{\rm SL}$. Second, $C_{\rm SL}/\beta$ equals the supremum
of $E[f(X)-f(Z)]$ over even functions with locally absolutely
continuous derivative and $0\le f''\le1$ a.e. Integrate twice
from zero and take $f''=1_{\{R>0\}}$. This formulation keeps a
bounded curvature and exposes the cancellation lost by taking
absolute values of individual charge differences.

E55 (4) with hot width $2W$, cold length $2H$ gives
$$
 B>\frac{1}{18a}-\frac{T_f+2(D_{\rm pen}+T_c)}{6a}
$$
under its hypotheses, including $Y(H,2W)\ge.15$. Here $D_{\rm pen}$
is E55's weighted sector error. Thus $1/9$ for $a=1/2$ is a
**pre-error** budget. Changing aspect changes the endpoints of
the iteration as well as the two contributions. In particular
this comparison alone does not prove a faster physical flow.

## 2. The fixed-size limit

Use $g,d,S$ of E59, with $\Delta$ meaning wide minus base at
fixed $H$. For uniform $u\in[-1,1]$ put
$$
 v=1-u^2,\quad b=h^2+2v,\quad q=\frac{v}{12HW},\qquad
 A=(3u^2-1)\Delta g-\frac{1+u^2}2\Delta d-u^2\Delta S .
$$
For each fixed geometry and $h>0$, with $\phi_b$ the centered
Gaussian density of variance $b$,
$$
 \lim_{\beta\to\infty} C_{\rm SL}
 =2\int_0^\infty
 \left[E_u\{\phi_b(t)(A+q(1/b-t^2/b^2))\}\right]_+dt.       \tag{1}
$$
Indeed use angles $zk/\sqrt\beta$ with $z=1/\sqrt a,\sqrt{2/a}$
in E59 section 3. In both cases $z^2V=2H^2$, so the only explicit
change in the correction is the cosine quartic $1/(12HW)$.
Integrating the E59 tail once gives $A\phi_b-q\phi_b''$.
The weighted density convergence there allows this extra
integration by the first inequality between costs in section 1.
The signed version equals $G_*=-(2\Delta d+\Delta S)/3$.

Here are quadratures at $H=32$, retaining the quartic term.

| $a$ | $G_*$ | Tail | Stop-loss | $1/(18a)-C_{\rm SL}$ |
|---:|---:|---:|---:|---:|
| .5 | .03988 | .04018 | .03996 | .07115 |
| 1 | .00292 | .01662 | .01058 | .04497 |
| 2 | .00001 | .02960 | .01711 | .01067 |

## 3. Proof of the tall bound

Set $H=2W$. Write $g_0=\Delta g$, $d_0=\Delta d$, $s_0=\Delta S$.
Here $d_0,s_0\le0$ by E50 and $g_0>0$ as checked below. Bounding
(1) inside the expectation costs at most
$$
 G_*+\frac{2p}3\sqrt{\frac{p}{3g_0-d_0/2-s_0}}+\frac1{48HW},
 \qquad p=(g_0+d_0/2)_+.                                   \tag{2}
$$
The middle term integrates the negative part of $A$, a quadratic
in $u$. The last bound uses $v/b\le1/2$ and
$E[(1-\chi_1^2)_+]=2\phi_1(1)<1/2$.

For even $4\le H<32$ [check_tall.py](check_tall.py) encloses
the finite Fourier sums directly with rational arithmetic. It
brackets $\pi$ between consecutive decimals at 15 places and
uses alternating sine sums on $[0,\pi/2]$ with the midpoint
frequency handled exactly. All roundings in the enclosure go
outward. The largest upper bounds in (2) are .062790 for $H=4,6$
and .049228 for $8\le H<32$.

For $H\ge32$ abbreviate $j=\min(k,H-k)$ for nonzero horizontal
modes, $x=\sin^2(\pi j/H)$, $l=1/\sqrt{x(1+x)}$ and
$w=H\operatorname{asinh}\sqrt x$. Define
$F=2xl+x(1-x)(1+2x)l^3/2$.
E53's Poisson sums and $\coth(w/2)-\coth(w)=1/\sinh w$ give
$$
 3G_*=\sum_{k=1}^{H-1}\left\{
 \frac{F/H}{\sinh w}+\frac{1-x}{2(1+x)}
 \frac{\cosh w}{\sinh^2 w}\right\},\qquad
 g_0=\frac1{24}+\frac1{12H^2}
       -\sum_{k=1}^{H-1}\frac{l}{4H\sinh w}.
$$
The zero horizontal mode supplies the first two terms of $g_0$.
For $j=1,\ldots,5$ lower bounds on $w$ are
$(3.13,6.20,9.16,11.96,14.57)$ and upper bounds on $F/H$ are
$(.166,.093,.073,.066,.064)$. Use concavity to evaluate the
lower bounds on $w$ and $H\sqrt x$ at $H=32$, and
$F/H\le2\pi j/H^2+1/(2H\sqrt x)$. For $j\ge6$ use
$w\ge1.76j$ by the chord bound and $F/H\le2/H+1/(4j)$.
The summand for $3G_*$ is then below $1.3e^{-1.76j}$.
Summing with multiplicity at most two gives $G_*<.041$.

For $g_0$, $l/H\le1/(2j)$ bounds the subtraction by
$1/(4\cdot11.4)+.51e^{-3.52}/(2(1-e^{-1.76}))<1/24$ using
$\sinh(3.13)>11.4$. Retaining just the first pair, $w\le\pi$
and $l/H\ge1/(\pi\sqrt{1+(\pi/32)^2})$ give $g_0<.0285$.
The second summand of $3G_*$ is entirely from $-s_0$.
Keeping this pair there gives $-s_0>.084$ using
$\sinh\pi<11.6$. In (2) bound $p\le g_0$ and use monotonicity
of $g_0^{3/2}/\sqrt{3g_0+.084}$ to obtain **less than .049**.
The rational checker includes these numerical inequalities.
The order of limits is essential. No common threshold in $\beta$
is supplied.

## 4. Finite coupling

[Driver](sample_aspects.py) · [Analysis](check_aspects.py) · [Other proposals](E61-magnet.md)

Each geometry uses eight independent E55 chains, 24,000 sweeps
per chain for $H<16$ and 16,000 otherwise, plus 20% warmup.
For a Gaussian centered at $m$ the call is
$(m-t)\Phi((m-t)/h)+h\phi_1((m-t)/h)$. Use measured weights to
charge 24, integrate on $[0,16]$ at steps .005 and .0025 and check
against the signed second moment. The E55 prefix ends at spin
6 or 8 as in E55. Noisy cold sector differences in the far tail
can be negative, particularly at $H=16,\beta=1.5$. The plug-in
calculation retains those values without clipping. Only hot weights
enter logarithms. None of these comparisons certifies the exact
input means. Delete-one standard errors across seeds omit mixing,
nonlinear and cutoff biases.

| $H$ | $\beta$ | Tall tail → SL | Square tail → SL | Tall E55 minus SL | Square E55 minus SL | Direct parallel loss minus SL, tall / square |
|---:|---:|---:|---:|---:|---:|---:|
|4|1.5|.0792 → .0636|.0157 → .0072|.0475 ± .0012|.0482 ± .0008|.1233 / .1292|
|4|2|.0733 → .0663|.0180 → .0109|.0448 ± .0021|.0441 ± .0007|.0922 / .1026|
|8|1.5|.0673 → .0510|.0138 → .0038|.0600 ± .0011|.0516 ± .0007|.1245 / .1347|
|8|2|.0607 → .0482|.0161 → .0102|.0629 ± .0029|.0443 ± .0019|.0897 / .0914|
|16|1.5|.0493 → .0341|.0113 → .0017|.0754 ± .0017|.0526 ± .0012|.1272 / .1470|
|16|2|.0562 → .0424|.0143 → .0089|.0687 ± .0042|.0393 ± .0054|.0963 / .0731|

The tall advantage is strongest in the conditional bound. Under
the directly measured loss the ordering varies. At $H=16,\beta=2$
the tall and square raw gains are $.0378\pm.0057$ and
$-.00002\pm.00371$. The stop-loss estimate preserves the signed
cancellation more closely than E59's first tail integral.

~~~sh
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -Wall -Wextra -Werror check_columns.cpp -o ../scratch/aspect_col
python3 -B -W error sample_aspects.py ../scratch/aspect_col > aspects.txt
python3 -B -W error check_tall.py
python3 -B -W error check_aspects.py
~~~
