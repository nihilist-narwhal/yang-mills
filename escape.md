# Can high end correlation persist through a boundary sweep?

[Map](proof-map.md) · [Collar estimates](collar.md) · [Surface rotations](surface.md) · [Finite checks](check_escape.py)

**Conditional route to the gap.** A single adversarial starting
field may still have high expected end correlation after a sweep.
One can allow this if every exterior event with high *average*
correlation has sufficient probability of breaking up. This
includes very small events. The Wilson exit estimate below is open.

## 1. A conductance test

Use the cuts, stationary Wilson measure and deterministic patch
updates of [collar §5](collar.md). Let $U$ be stationary and $V$
the field after one schedule. Write $A$ for the unexpanded core,
$\rho$ for conditional maximal correlation between the exclusive
ends of the enlarged box, $R$ for the shortest core side and
$N=\max(1,R/b)$. One shell sweep has $J\le C N^3$ updates at
fixed offsets. Each update lies in a side-$b$ cube beyond
plaquette range of $A$. Allow overlapping updates. The condition
also works with any exterior-measurable gauge-invariant upper
bound on $\rho$ in $[0,1]$, for example a capped replica bound.

Choose $0<r_0<r_1<5/32$. For every positive-probability
gauge-invariant event $E$ measurable outside **the core** require
$$
 E[\rho\mid U\in E]>r_0
 \quad\Longrightarrow\quad
 \Pr(V\notin E\mid U\in E)\ge \kappa_N .                    \tag{1}
$$
In particular the whole space forces the ordinary mean to be
at most $r_0$. The event can use the collar and all frozen data.
An event depending solely on untouched links never exits, so
the mean conditioned on those links must also pass. The test
does not follow from decay of the marginal bad probability.

**Sufficient input.** It suffices to have (1) with
$\kappa_N\ge cN^{-\nu}$, $0\le\nu<3/2$, with fixed constants
on the required hierarchy at all fine cutoffs and large volumes.
As in the collar test, choose the constants first, then a large
finite hierarchy. The physical conclusion retains the reconstruction,
bounded approximation and totality inputs in [replica §3](replica.md).
This is one sufficient route. Failure of (1) alone has no converse
implication for the physical spectrum.

## 2. Why this tests the right weighting

Set $h=D_Au$ for any real square-integrable $u$ and put
$\psi(U)^2=E[h^2\mid U_{A^c}]$. We may additionally average this
square over independent Haar changes of frame at all vertices.
This preserves both $E\psi^2$ and $E[\rho\psi^2]$ since the law
and $\rho$ are gauge invariant. Thus even for general $u$ it
suffices to consider invariant events.

Conditional on the exterior trajectory, the common core has its
unchanged conditional law. Indeed the schedule observes no core
link in any update kernel and leaves the immediate neighbors
fixed. The reverse triangle inequality for the two conditional
$L^2$ norms, including the same Haar change of frame on both
sides, gives
$$
 E|\psi(U)-\psi(V)|^2\le E|h(U)-h(V)|^2
 \le 4\sum_i\|D_{S_i}u\|^2=:4Q .
$$
Here the joint law is gauge invariant by covariance of each
update. The last step is [collar (8)](collar.md) and commutation
with $P_A$.

Apply (1) to $E_t=\{\psi^2>t\}$. For each $t$, the integral
of $\rho-r_0$ on $E_t$ is either nonpositive or bounded above
by the outgoing probability flow divided by $\kappa_N$.
Integrate over $t\ge0$. Stationarity equates positive and negative
mean drops, without requiring reversibility of the schedule.
Consequently
$$
 \begin{aligned}
 E[(\rho-r_0)h^2]
 &\le \frac{E|\psi(U)^2-\psi(V)^2|}{2\kappa_N}\\
 &\le \frac{2}{\kappa_N}\|h\|\sqrt Q
 \le (r_1-r_0)\|h\|^2+\frac{Q}{(r_1-r_0)\kappa_N^2}.
 \end{aligned}                                                \tag{2}
$$
In particular if $E[\rho h^2]>r_1\|h\|^2$ a positive-mass
superlevel with mean above $r_0$ has exit at most
$2\sqrt Q/((r_1-r_0)\|h\|)$. This is a way to extract a trap
from an actual low-cost test function.

The child costs dominate $E[(1-\rho)h^2]$. Integrating in
translation as in the collar proof gives
$$
 V_A\le L V_C+
    \frac{J b^4}{|A|(1-r_1)(r_1-r_0)\kappa_N^2}G_b,
 \qquad L=\frac{2w}{1-r_1},\qquad w=\tfrac9{16}(1+8/b)^4 .
$$
The additive coefficient is $O(N^{2\nu-1})$. With $k$ rounds,
the $j$th round (starting at zero) has $N\asymp w^{j-k}$ on
all four cuts. After division by $w^{-2k}G_b$, the final term
is $(w^2L^4)^k$ and the errors are bounded by a constant times
$$
 \sum_{j=0}^{k-1}(w^2L^4)^j(w^{3-2\nu})^{k-j}.
$$
Both bases stay strictly below one at fine cutoff. This reaches
the localization threshold of [collar §2](collar.md). The power
$3/2$ comes from the number of patches on a three-dimensional
face and the square in (2). No sharpness claim is intended.

## 3. How much does this change the question?

The control experiment uses $n$ binary spins and score one
if at least 70% are positive, zero otherwise. The score can
literally be realized as the correlation of two fair end bits
that agree on that event and are independent otherwise.

* Independent fair spins each keep their value with probability
  0.8 and otherwise refresh. The nonconstant product eigenvalues
  are $0.8^j$ for degree $j\ge1$. Thus **every** event of mass $p$
  has exit at least $0.2(1-p)$ by applying the spectral bound
  to its centered indicator. With $r_0=0.1$, an event qualifying
  in (1) has mass at most ten times the score mean. This passes
  (1) even as the worst post-sweep score tends to one.
* A tilted Curie–Weiss law assigns each configuration log weight
  $1.6m^2/(2n)-0.04m$ for spin sum $m$. A sweep is $n$ random
  single-site heat baths. The positive well is rare and persistent.

| Model at 400 spins | Score mean | After all plus | Exit from score-one event |
|---|---:|---:|---:|
| Independent | $3.83\,10^{-16}$ | $>0.999999$ | 0.9938 |
| Tilted | $4.47\,10^{-13}$ | $>0.999999$ | $3.54\,10^{-17}$ |

[The script](check_escape.py) computes the count transition
matrices, summing outgoing flow directly to avoid cancellation.
These are diagnostic models. The Wilson question is whether a
large conditional singular value singles out a persistent set
under the actual patch kernels.
