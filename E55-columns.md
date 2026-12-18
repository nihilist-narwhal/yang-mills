# E55. Charge sectors from an integrated twist

[E52 comparison](E52-rotor.md) · [Strip benchmark](E53-strips.md) · [Widening](E54-winding.md)

We test the actual sector weights beyond narrow strips. The
conditional identity and tail bounds below are exact. The input
means in the tables are Monte Carlo estimates. In particular the
computed comparison margins are **not certified lower bounds**.

## 1. A bounded estimator without twist inversion

Let $H$ be length in the twist direction and $W$ the transverse
width. Take nearest-neighbor O(3) and a twist $\alpha$ around the
third axis. Write
$$
 Z(\alpha)=\sum_{m\in\mathbb Z}Q_m e^{im\alpha},
 \qquad q_m=Q_m/Q_0 .
$$
Here $Q_0$ is the neutral magnetic charge trace, distinct from
the singlet trace. The untwisted transfer commutes with rotations,
so $Q_m=\sum_{\ell\ge |m|}Z_\ell(H)$ in E52 notation. Thus
$$
 Z_\ell(H)/Q_0=q_\ell-q_{\ell+1},\qquad
 Y_H=\frac{2\sum_{m\ge1}m^2 q_m}{1+2\sum_{m\ge1}q_m}.          \tag{1}
$$

Give the twist uniform prior and sample the **joint Gibbs law**
of spins and twist. Put $z_{xy}=n^1_{xy}+i n^2_{xy}$ and
$C_x=\sum_y\overline z_{xy}z_{x+1,y}$, omitting the seam phase.
Write $a_x=\beta|C_x|$, $\Phi=\sum_x\arg C_x$. Then
$$
 q_m=E\left[\cos(m\Phi)\prod_{x=0}^{H-1}
                 \frac{I_m(a_x)}{I_0(a_x)}\right].             \tag{2}
$$
To prove it, independently rotate the columns about the third
axis. Hold column zero fixed and include the seam angle as the
last variable. The change from $H-1$ rotation angles and $\alpha$
to $H$ successive angular increments is a Haar-preserving torus
bijection. Their sum is $\alpha$ modulo $2\pi$. Conditional on
column shapes the increments are independent with density
proportional to $\exp[a_x\cos(\delta_x+\arg C_x)]$. Multiplying
their Fourier coefficients gives (2). Equivalently perform this
averaging on each group orbit in the original integral. A zero
$C_x$ kills positive modes. The estimator has absolute value at
most one. Cancellation can still make relative errors large.

There is a direct tail bound. With $a=\beta W$ define
$$
 U_H(m)=\exp\{-H[m\operatorname{asinh}(m/a)-\sqrt{a^2+m^2}+a]\}.
$$
Then $0\le q_m\le U_H(m)$. Shift the Bessel integral by an
imaginary angle $s$ with the decaying sign. Its absolute ratio is
at most $e^{-ms} I_0(a_x\cosh s)/I_0(a_x)
\le e^{-ms+a(\cosh s-1)}$. Optimize at
$s=\operatorname{asinh}(m/a)$. This also gives a bound uniform
in width for fixed $H/W$ and $\beta$ by using $W\ge1$ and
$m\operatorname{asinh}(m/a)-\sqrt{a^2+m^2}+a
=\int_0^m\operatorname{asinh}(u/a)du\ge m^2/[2(a+m)]$.

## 2. E52 with only finitely many measured sectors

Use charges through $m=J+1$ at times $H$ and $2H$ with $W=2H$.
Form the hot and cold weights by (1) and use the suffix maximum
of the hot slopes on this prefix for the reference $f$ of E52,
taking $f_0=0$. Suppose the last slope is positive. Extend that
slope linearly in Casimir beyond $J$. On the prefix the hot
mean dominates the reference mean by likelihood ratio. Adding
the hot tail can only increase its mean. Hence the adverse
hot error is bounded by
$$
 T_f=\frac{\sum_{\ell>J}d_\ell x_\ell e^{-f_\ell}}
             {\sum_{\ell\le J}d_\ell e^{-f_\ell}}.
$$
The code bounds the numerator by its first term over one minus
the next-to-first ratio when the latter is below one. Successive
ratios decrease.

At $2H$ bound the adverse prefix difference by the positive terms
in E52's covariance identity, denoted $D$. Adding the reference
tail increases its mean. The cold physical tail in the numerator
is bounded by
$$
 T_c=(2m+1)m(m+1)U_{2H}(m)
         +\sum_{j>m}6j^2 U_{2H}(j),\qquad m=J+1 .               \tag{3}
$$
Indeed telescope the differences in (1) against $d_j x_j$.
The full cold denominator in units of its neutral trace is at
least one. The series in (3) is bounded by replacing $U(m+k)$
by $U(m)\exp[-2Hk\operatorname{asinh}(m/a)]$ by convexity of
the rate, then summing the quadratic times a geometric series.
Combining with E52 gives, for exact input and $Y_H\ge .15$,
$$
          B=Y_H/2-Y_{2H}>
          \frac1{18}-\frac{T_f+2(D+T_c)}6.                    \tag{4}
$$
It suffices to check the initial stiffness threshold on the
truncated sector mean. No sign or concavity assumption is made
on any discarded sector. A bound on $D$ for a growing
large-stiffness interval remains open.

## 3. Experiments

[Sampler](check_columns.cpp) · [Driver](sample_columns.py) · [Per-seed data](columns.txt) · [Analysis](check_columns.py)

Each run alternates a site heat bath, overrelaxation and the
entire conditional column update from `1. The latter uses
von Mises draws by rejection and refreshes the total twist.
The Bessel ratios use backward recurrence, checked against SciPy.
Eight independent seeds per geometry, 4,800 warmup and 24,000
measurement sweeps each. Errors below are delete-one estimates
across runs. They exclude mixing bias and the nonlinear bias
from taking differences, logs, maxima and positive parts.
The stiffness calculation uses charges up to 24. The suffix
calculation uses $J=6,8,10,12$ at $\beta=1.5,2,3,4$ respectively.

At width 4, time 2 and $\beta=1$ the first hot slopes from
(2) are $.36368,.38966$ versus $.36380,.38926$ from E53.
At width 16, time 8 and $\beta=2$ they are $.1003,.2009$.
The failure of thermal concavity persists in these estimates.

| $W$ | $\beta$ | $Y_H$ | Direct $B$ | RHS of (4), sampled inputs |
|---:|---:|---:|---:|---:|
| 8 | 1.5 | 1.094 | .1388 ± .0012 | .0554 ± .00003 |
| 8 | 2 | 1.828 | .1117 ± .0032 | .0548 ± .0005 |
| 8 | 3 | 3.205 | .1034 ± .0083 | .0514 ± .0045 |
| 8 | 4 | 4.549 | .0964 ± .0064 | .0469 ± .0067 |
| 16 | 1.5 | .789 | .1379 ± .0017 | .0555 ± .00003 |
| 16 | 2 | 1.604 | .0937 ± .0036 | .0524 ± .0024 |
| 16 | 3 | 3.000 | .0907 ± .0053 | .0509 ± .0035 |
| 16 | 4 | 4.363 | .0823 ± .0125 | .0475 ± .0096 |

The cold remainder bound (3) is below $.00027$ in every row.
For the last row, $T_f\approx .00050$, $D\approx .02396$ and
$T_c\approx .000004$. Here the active issue is the low-spin
comparison. The estimates cannot establish a uniform margin.
The previous $-.018$ bound on $A$ only applies to fixed-size
limits and cannot be inserted at these finite couplings.

An independent estimate of $B_1=-A$ from (1) gives
$-.0137\pm.0013$ at $L=8,\beta=1.5$, agreeing with the direct
current measurement in E50. At $L=8,\beta=2,3,4$ the estimates
are consistent with zero within their errors. They do not resolve
a sign throughout the crossover.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror check_columns.cpp -o /tmp/cols
python3 -B -W error sample_columns.py /tmp/cols > columns.txt
python3 -B -W error check_columns.py
~~~
