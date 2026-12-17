# Leaving a collar lets the replica test tolerate bad exteriors

[Map](proof-map.md) · [Corner attack](corner.md) · [Original criterion](replica.md) · [Checks](check_collar.py)

**Improvement.** The end correlation bound need not hold at
every exterior. It suffices outside exceptions that become
sufficiently unlikely when specified small patches of the
exterior are redrawn. This can be checked conditionally, even
if an unknown test function concentrates on those exceptions.
For a defect requiring two distant patches, the mixed-response
estimate of [scramble.md](scramble.md) gives an additional
distance factor. A small *unconditional* probability by itself
does not meet the hypothesis.

The conclusion is a sufficient criterion. Its ordinary-exterior
input remains open for physical Wilson boxes.

## 1. One enlarged cut

Use the unpinned periodic Wilson law. For a rectangle $A$ of
free links selected by their midpoints let $P_A$ condition on
its exterior and $D_A=I-P_A$. Write
$$
 V_A(u)=\frac1{|A|}\int \|D_{A+c}u\|_2^2\,dc,\qquad
 G_b(u)=V_{[0,b]^4}(u).
$$
Here $|A|$ is the Euclidean volume of the rectangle in lattice
units. The integral is over all translations on the torus.
Take $b=B/a$ for fixed physical $B$ and mesh $a$.

Enlarge $A$ about its center by $\lambda=1+8/b$ in each
direction to $A^+$. Split $A^+$ into two overlapping children
of fraction $t=9/16$ along the selected direction, retaining
the other lengths. Let $C$ denote the child shape. We only
use shapes with minimum side at least $b/\lambda^3$, so the
collar has thickness greater than two at fine mesh.

**Open input for this cut.** For almost every placement suppose
the conditional maximal correlation between the two exclusive
ends of $A^+$ is at most $r<5/32$ outside a bad event $E$ in
the exterior of $A^+$. A bound $Z_m-1\le r^{2m}$ as in
[replica.md §2](replica.md#2-a-finite-cycle-of-conditional-replicas)
is sufficient on these good exteriors.

Require $E\subseteq\bigcup_{i=1}^J E_i$ with the following
local redrawing property. For each $i$ specify a mask $S_i$
of links outside $A^+$ contained in a side-$b$ cube whose center
is a fixed offset from the translated center of $A$. The shape
of the mask may depend on the placement, including rounding,
but is specified independently of the field. Require
$$
       \Pr(E_i\mid S_i^c)\le p_i\quad\text{a.s.},\qquad
                 \sum_i p_i\le p<1/2.                         \tag{1}
$$
Here $S_i^c$ means all other links. One may use a larger event
$E_i$ than the exceptional configurations of interest. The
cover does not require independence between events.

**Finite inequality.** For every $u\in L^2$, with
$w=t\lambda^4$,
$$
 V_A(u)\le L V_C(u)+D\,\frac{b^4}{|A|}G_b(u),\qquad
 L=\frac{2w}{(1-r)(1-2p)},\quad D=\frac{2J}{1-2p}.             \tag{2}
$$
The estimate is relative to the energy of $u$. There is no
error proportional to its sup norm or the total volume.

**Proof.** Suppress the translation. On good exteriors apply
[the two-child calculation](boxes.md#5-an-end-to-end-test-using-only-two-predictions)
to the conditional law in $A^+$. Because $1_{E^c}$ is
measurable outside both rectangles, nested projections give
$$
 (1-r)\|1_{E^c}D_Au\|^2
 \le(1-r)\|1_{E^c}D_{A^+}u\|^2
 \le\|D_{C_1}u\|^2+\|D_{C_2}u\|^2 .
$$
For $h=D_Au$, split $h=P_{S_i}h+D_{S_i}h$. Conditional
expectation and (1) give
$$
 \|1_{E_i}h\|^2\le 2p_i\|h\|^2+2\|D_{S_i}h\|^2 .
$$
No plaquette meets both $A$ and $S_i$. The projections commute,
so $\|D_{S_i}h\|\le\|D_{S_i}u\|$. Each squared cost is bounded
by the redraw of its containing cube. Integrating with
$dc/|A|$ gives at most $b^4 G_b/|A|$ per mask by the fixed
offset. The two child terms each integrate to $w V_C$. Combine
the good and bad estimates and absorb $2p V_A$. This proves (2).
The collar ensures commutation even for a marker right on the
boundary of the larger box.

## 2. The complete iteration

Use (2) in each of four successive directions, enlarging each
current rectangle just before cutting. A round takes a cube
of side $R$ to one of side $wR$. For $k$ rounds start at
$N b$, $N=w^{-k}$, ending exactly at $b$. In the last round
after $j$ cuts, $1\le j\le4$, the shortest side is
$b/\lambda^{4-j}$. The previous rounds have larger sides.
Take the torus large enough to contain all enlarged boxes
without wrapping ambiguities. The number of shapes $4k$ stays
fixed as the cutoff is removed.

After $j$ cuts the volume is $N^4 b^4 w^j$. Iterating (2) gives
$$
 \frac{V_{Nb}(u)}{N^2 G_b(u)}
 \le H_b:=\frac1{N^2}\left[
 L^{4k}+\frac{D}{N^4}
             \frac{(L/w)^{4k}-1}{L/w-1}\right].              \tag{3}
$$
For $G_b=0$ the function is constant. The right side is at most
$(1+D/(L/w-1))(w^2L^4)^k$.
Therefore it suffices that $J$ is fixed and
$$
                  (1-r)(1-2p)>27/32 .                        \tag{4}
$$
Indeed at $\lambda=1$, $w^2L^4=[(27/32)/((1-r)(1-2p))]^4$.
Choose $k$ large but fixed, then $b$ large. With
$\alpha=(2\sqrt2/\pi)^4$ and $C_b=(32\pi^2/3)(1+1/b)^6$,
this makes $H_b<\alpha^2(1-1/N)^6/C_b$ with a uniform margin.
The localization proof in [redraw.md §3](redraw.md#3-the-cost-of-localizing-a-whole-box-update)
now gives
$$
  \|L_bu\|^2\ge\frac{\alpha^2(1-1/N)^6/H_b-C_b}{(N-1)^2}G_b(u),
$$
where $L_b$ is the whole-box generator, distinct from the scalar
coefficient $L$ in (2). The rest of [replica.md §3](replica.md#3-sufficient-criterion-with-no-pin-or-update-tail)
applies unchanged, including its reconstruction, bounded
approximation and totality hypotheses for the physical conclusion.

For example $r=0.05$, $p=0.005$, $J=8$ satisfy (4).
In the limiting constants $k=19$ gives $H_\infty\simeq0.004009$
against $0.004100$. The ratio of largest to smallest side is
about $55{,}934$. This large cost is a limitation of the proof.
The parameters are illustrative, not estimates of Wilson end
correlations.

## 3. When a bad exterior needs two separated patches

Suppose each $E_i$ in (1) has two masks $S_i,T_i$ separated
from each other by more than one in sup distance. Require the
sum of the two conditional probability bounds for $E_i$ to
be at most $p_i$. With $S=S_i,T=T_i$, use the orthogonal split
$$
              h=P_Sh+P_TD_Sh+D_TD_Sh .
$$
By Cauchy the first two terms restricted to $E_i$ have combined
norm at most $\sqrt{p_i}\|h\|$. Thus the last term in the
bad-event estimate improves to $2\|D_TD_Su\|^2$ by commutation
with $D_A$. This can always be bounded by the old single-mask
cost, so (2) still holds.

Here is the extra gain for slow modes. Suppose the two masks
fit within side-$b/2$ cubes at fixed offsets at least $(M+1)b$
apart, $M\ge2$, $Mb$ less than half each period. Write
$\epsilon=\|L_bu\|^2/G_b(u)$. Then
$$
 \frac1{|A|}\int\|D_TD_Su\|^2dc
 \le \frac{b^4}{|A|}\,G_b(u)\,
          \min\{1,\ 16(C_b/M^2+\epsilon)\}.                    \tag{5}
$$
To verify this, let $y$ be the translated center for $S$ and
let $z$ range in the side-$b/2$ cube about the other center.
Both full side-$b$ redraws contain their masks and the two
cubes are beyond plaquette range. Their mixed squared loss
dominates the masked one by nested projections and commutation
across the two locations. Average over $z$ with normalization
$16\,dz/b^4$ and then translate $y$. The weighted second
moment in [scramble.md (1)](scramble.md#1-the-mixed-estimate)
gives (5). The bound is especially useful when the two marks
are separated by a macroscopic fraction of a large parent.
It says nothing about a bad event stable to both redraws.
The finite criterion in §2 uses the conservative factor one.

## 4. Exempting the corner attack

Consider the unpinned SU(2) placement of [corner.md](corner.md)
when $A^+$ contains the internal edges of a rectangular vertex
box. For each of the eight lines parallel to the cut axis,
choose one transverse spoke direction. Choose two ordinary
spokes on it near one quarter and three quarters of the length.
Let $E_i$ require at both locations
$$
                    |V_1+V_2|\le \delta/\sqrt\beta              \tag{6}
$$
for the two exterior staple fields of the spoke. This contains
the exact cancellation and a tolerance of the order of the
link fluctuation, with a sufficiently small constant $\delta$.
The test is invariant under a common change of endpoint frames.
Use the outer parallel edge of one staple at each location as
its one-link mask. The chosen edges are outside $A^+$ with
bounded rounding errors relative to fixed offsets. For other
placements the exemption may be empty. The nearly canceled
families are allowed to be arbitrarily bad.

Conditional on all other links the marked quaternion has
density proportional to $e^{h\cdot q}$, $|h|\le6\beta$. Its
maximum relative to normalized Haar is at most $C\beta^{3/2}$
for $\beta\ge1$, by integrating on a ball of radius
$\beta^{-1/2}$ around a maximizer. The staple map is an isometry
with everything else fixed. The cap in (6) has Haar volume at
most $C'\delta^3\beta^{-3/2}$. Thus for either marker, uniformly
over all the other links, the conditional probability is at most
$C''\delta^3$. For example an explicit bound is
$C''=e^{3}\pi^5/32$ for $0<\delta\le1$. Indeed a geodesic ball
of radius $1/\sqrt\beta$ has Haar volume at least
$8/(3\pi^3\beta^{3/2})$ and log density drop at most three.
A chordal cap of radius $\delta/\sqrt\beta$ lies in a geodesic
ball of radius $\pi\delta/(2\sqrt\beta)$, of volume at most
$\pi^2\delta^3/(12\beta^{3/2})$.

Consequently $J=8$, $p=16 C''\delta^3$ suffice, and $\delta=0.01$
gives $p<0.005$. On large parents the two-marker gain in (5)
also applies. This establishes that the replica proof can
tolerate the whole family (6) if it works elsewhere. It does
not show that (6) lists all dangerous exteriors. In particular
a collective boundary condition that remains bad under the
allowed local changes could still defeat the method.

Run `python3 -B -W error check_collar.py` for the constants,
conditional projection tests, and a concentration example where
a rare pair of markers carries most of a response.

## 5. A broader test using a sweep of the entire boundary

One need not enumerate the bad events. There is another
sufficient criterion using a **finite number of sweeps** around
the enlarged cut. It allows noncommuting updates and arbitrary
dependence between patches. It retains a worst-case requirement
on the starting data after averaging the redraw randomness.

Let $\rho(e)$ be the maximal correlation of the exclusive
ends in $A^+$ for its given exterior. One may instead use
$\min(1,(Z_m(e)-1)^{1/(2m)})$ from the replica calculation
as an upper bound. Use the same midpoint geometry and
$\lambda$ as in §1. For each placement run a specified sequence
of conditional redraws on sets $S_i$ beyond plaquette range
of $A$, each contained in a side-$b$ cube at a fixed translated
offset. They may reach into the gap between $A$ and $A^+$.
Let $U_0$ be the initial field and $U_J$ the output. The
schedule is independent of the field.

**New open input.** For a common $r_0<5/32$, suppose
$$
      E[\rho(e(U_J))\mid U_0]\le r_0 \quad\text{a.s.}            \tag{7}
$$
at the required shapes and placements. The expectation averages
only the updates. In particular (7) does not permit an arbitrary
exceptional set of initial fields. Assume the schedule size
obeys $J b^4/|A|\le K$ with $K$ fixed independently of cutoff,
volume and round count.

**Why a whole sweep fits.** All links influencing the conditional
law inside $A^+$ are in a one-plaquette neighborhood of its
boundary or inside. The exterior ones are screened from $A$
by the collar. Cover that shell by side-$b$ cubes on an offset
grid of pitch $b/2$, clipping their update sets to links beyond
plaquette range of $A$. For shortest side $R$ and bounded aspect
ratio, $O((1+R/b)^3)$ cubes suffice by covering the eight faces
and a bounded thickness around their edges. Thus even a
constant times $1+R/b$ repeated sweeps fit the budget. These
counts concern physical patches rather than individual lattice
links. A fixed list of additional local redraws fits as well.

**Energy cost of a noncommuting sweep.** Take $U_0$ stationary,
and put $h=D_Au$. For any deterministic schedule,
$$
       E|h(U_J)-h(U_0)|^2\le 4\sum_i\|D_{S_i}h\|^2.              \tag{8}
$$
Indeed let $v_0=h$, $v_i=P_{S_i}v_{i-1}$ and
$d=\langle h,h-v_J\rangle$. Stationarity and the adjoint
reversal of the product give $2d$ on the left. Telescoping,
$$
 d=\sum_i\langle D_{S_i}h,D_{S_i}v_{i-1}\rangle,\qquad
 \sum_i\|D_{S_i}v_{i-1}\|^2=\|h\|^2-\|v_J\|^2\le2d.
$$
Cauchy gives (8). There is no additional factor of $J$.
Each $P_{S_i}$ commutes with $P_A$ regardless of other updates.

By stationarity, the triangle inequality and (7)–(8),
$$
 \|\sqrt{\rho}\,h\|_2\le \sqrt{r_0}\|h\|_2+
                 2\left(\sum_i\|D_{S_i}h\|^2\right)^{1/2}.
$$
For any $r_0<r_1<5/32$ squaring costs at most
$r_1\|h\|^2+[4r_1/(r_1-r_0)]\sum_i\|D_{S_i}h\|^2$.
The conditional child inequality gives the lower bound
$\|h\|^2-\|\sqrt{\rho}\,h\|^2$ on the sum of the two child
costs, by nested projections with exterior weight $1-\rho$.
Integrating in the center proves
$$
 V_A\le \frac{2w}{1-r_1} V_C+
         \frac{4r_1 K}{(r_1-r_0)(1-r_1)}G_b .                  \tag{9}
$$
Write the two coefficients as $L_*,D_*$. Over the $4k$ cuts
this gives
$$
 \frac{V_{Nb}}{N^2G_b}
 \le (1+D_* /(L_*-1))(w^2 L_*^4)^k .
$$
The same strict inequality argument as in §2 applies since
$r_1<5/32$. Choose $K,r_0,r_1$ first and take enough rounds
for that budget. Only finitely many shapes are needed for
the chosen constants. The required estimate (7) is on those
shapes and must survive the physical cutoff limit.

**Concrete application.** End the sweep by redrawing one of
the marked exterior links for each of the eight lines in §4.
These final links can be separated, so later updates do not
alter the other marked staples. Even starting exactly at the
tuned attack, the probability of finishing in that family is
at most $8 C''\delta^3$ by conditional resampling and the union
bound. Charge that much in (7) using $\rho\le1$ there. This
controls only the designated attack's contribution. It leaves
the other exteriors in (7) to be bounded.

## 6. Finite stress test

The script enumerates eight binary variables in an open chain.
The two endpoint bits $S,T$ are markers. The six inner spins
have coupling 1.2, with an extra field 7 on the first or last
spin when the corresponding marker is zero and a log weight
penalty 14 per nonzero marker. Use the first and last inner
spins as the exclusive ends. This one-dimensional check uses
different cut proportions from the four-dimensional iteration.

| Quantity | Numerical value |
|---|---:|
| Largest correlation when at least one marker is zero | 0.00080225 |
| Correlation with both markers one | 0.40265285 |
| Equilibrium probability of both markers one | $1.64\times10^{-18}$ |
| Worst expected correlation after refreshing the two markers | $3.39\times10^{-6}$ |

Taking the product of the bad indicator and a middle spin makes
the bad event carry the entire conditional variance on the
four-spin core. The test checks the marker and sweep bounds
on this input and random inputs. A separate overlapping schedule
checks (8) with noncommuting projections. These are checks of
the finite inequalities, not estimates for the Wilson law.
