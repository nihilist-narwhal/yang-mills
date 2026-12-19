# E61. Why magnetization matching can increase the discrepancy

[Stop-loss](E60-tall.md) · [Neon's orientation split](neon/13-report.md) · [Claude's review](neon/14-claude-review.md) · [Sampler](check_magnet.cpp) · [Data](magnet.txt) · [Analysis](check_magnet.py)

## 1. What the directional signal measures

For a configuration of $V$ spins put $m=|\sum n_i|/V$, let $e$
be its magnetization direction, and set
$$
 E=\sum_i n_i\cdot n_{i+1},\quad
 P=\sum_i(e\cdot n_i)(e\cdot n_{i+1}),\quad
 J=\sum_i n_i\times n_{i+1},\quad j=e\cdot J,
$$
using horizontal neighbors only. E50's untwisted estimator
resolved along $e$ and averaged over perpendicular axes reads
$$
 K_\parallel=\frac\beta V(E-P-\beta j^2),\qquad
 K_\perp=\frac\beta{2V}(E+P-\beta(|J|^2-j^2)).
$$
These are direction-resolved integrands. A conditional Gibbs
measure with a constraint on $m$ need not have either as its
physical twist curvature. In particular signed directional
estimates need not be variances of any conditional charge law.

Put $e_0=1-E/V$ and $p_0=P/V-m^2$, the horizontal covariance
of the longitudinal component within the configuration. Then
$$
 K_\parallel=\beta(1-m^2)-\beta(e_0+p_0+\beta j^2/V),
 \quad
 K_\perp=\tfrac\beta2(1+m^2)-
       \tfrac\beta2(e_0-p_0+\beta(|J|^2-j^2)/V).
$$
Thus if $\delta=\beta(E_{\rm base}m^2-E_{\rm wide}m^2)$,
the explicit magnetization shifts on widening are $\delta$ and
$-\delta/2$. They cancel **identically** in the trace
$(K_\parallel+2K_\perp)/3$. The same holds for $p_0$.
A two-point estimate on $\delta$ alone cannot bound the current
difference by this decomposition. A separate relation with the
remaining terms would be needed.

## 2. Exact obstruction at high temperature

Under the independent spin law at $\beta=0$, conditioning on
$m$ preserves permutation invariance. Squaring the sum gives
$$
 E_0(n_i\cdot n_j\mid m)=\frac{V m^2-1}{V-1}\quad(i\ne j).
$$
At fixed size the Boltzmann density changes uniformly by
$1+O_V(\beta)$ even after conditioning. The current term costs
$O_V(\beta^2)$ in the estimator. Thus with **exactly the same
length density** $m$ in both boxes the conditional trace
difference (wide minus base) is
$$
 \frac{2\beta}{3}\frac{V(1-m^2)}{(V-1)(2V-1)}
 +O_V(\beta^2).
$$
This is strictly positive for fixed $m<1$ in the common interior
at small positive coupling. Disintegration statements hold almost
everywhere. By E54 the unconditional difference for a square
starts **negative at order $2H$**. Matching the whole length
distribution can destroy that cancellation already at degree
one. The calculation also applies to an overlap-weighted law
whose limiting mean of $1-m^2$ is positive. A coupling preserving
both marginals must additionally account for unmatched mass.

## 3. Direct test

Independently sample the untwisted square and wide box by a site
heat bath followed by overrelaxation. Average on 50 bins of
$m\in[0,1]$. Reweight each bin to the smaller of its two observed
masses and normalize by total overlap. This compares conditional
means on the shared part and changes both marginals. It does
not estimate $B_1$ after reweighting. The raw run uses eight
independent seeds per geometry, 32,000 sweeps each at $H=4,8$
and 18,000 at $H=16$, plus 20% warmup. Errors below are
delete-one estimates across runs, excluding mixing and bin bias.

| H | β | $\delta$ | $\Delta K_\parallel$ | $\Delta K_\perp$ | Raw trace difference | Overlap | Matched trace difference |
|---:|---:|---:|---:|---:|---:|---:|---:|
|4|1.5|.1761|.1799|−.1021|−.0081 ± .0009|.600|.1094 ± .0007|
|4|2|.1669|.1797|−.0908|−.0006 ± .0004|.607|.0998 ± .0004|
|8|1.5|.1578|.1723|−.1053|−.0128 ± .0007|.586|.1049 ± .0008|
|8|2|.1514|.1760|−.0897|−.0011 ± .0010|.590|.0876 ± .0011|
|16|1.5|.1408|.1558|−.1076|−.0198 ± .0034|.570|.1072 ± .0026|
|16|2|.1386|.1675|−.0891|−.0036 ± .0016|.585|.0766 ± .0019|

At $H=16,\beta=2$ the matched susceptibility shift is only
.0023 while the matched parallel difference remains .1908.
Doubling bin width gives a matched trace difference of .0718.
At $\beta=1$ and 3 the full results are in the script output.
These tests weigh against treating the conditional residual as tiny.

## 4. Embedded XY, heights and the conductance proposal

Condition on $u_i=n_i^3$ and write $J_e=\beta r_i r_j$ with
$r_i=\sqrt{1-u_i^2}$. The angular Fourier expansion gives
$\prod_e I_{j_e}(J_e)$ on integer divergence-free currents.
On the torus one needs **two periods** in addition to a periodic
height, or a height on the universal cover with additive jumps.
The horizontal winding is one such jump. A common height offset
leaves it invariant. Adding Gaussian noise to the jump changes
the observed variable and does not turn Bessel weights into
quadratic Villain weights.

There is a useful all-coupling bound behind the resistor idea.
For any closed real edge form $a$ of periods $(1,0)$ and
horizontal charge $M$,
$$
 E[e^{tM}\mid u]\le
 \exp\left(\sum_e J_e(\cosh(t a_e)-1)\right).
$$
Indeed $\sum a_e j_e=M$. Insert the imaginary angle on these
edges in the absolutely convergent current sum. In the spin
integral take absolute values and use
$\cos\theta\,(\cosh(t a_e)-1)\le\cosh(t a_e)-1$.
Minimizing the quadratic coefficient recovers the network
variance bound. Optimizing in $t$ and $a$ also bounds each
upper tail. The series beyond second order matters. In
particular the variance bound alone supplies no Gaussian
tail comparison. Averaging over $u$ requires the interacting
marginal with its conditional XY partition function.

A trial potential in $\log r$ may reproduce a perturbative
coefficient at fixed size. Its proposed cancellation requires
control of the correlations of $\log r$ with $J_e$ and of
near-pole configurations. Positivity of each conductance alone
does not imply the quoted numerical plateau. An upper bound on
the wide-box tail also leaves the subtractive half of E60 open.
The most useful next target would compare both geometries
before losing their common contribution.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror check_magnet.cpp -o ../scratch/mag_col
python3 -B -W error sample_aspects.py ../scratch/mag_col magnetic > magnet.txt
python3 -B -W error check_magnet.py
~~~
