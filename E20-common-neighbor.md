# E20. A common neighbor in every spatial volume

[Previous criterion](coupling.md) · [Electric model](midpoint.md) · [Interacting finite controls](magnetic.md)

## What extends

For SU(2) Wilson theory with half-trace action in infinite Euclidean
time on any finite cubic spatial box or torus with nondegenerate
plaquettes, the common-neighbor triple exists under either sufficient
condition below. Both include overlapping spatial plaquettes throughout.

* $\beta_e,\beta_s\in[0,10^{-3}]$, stride 1.
* Any finite $\beta_e\ge0$, integer stride $m=\lceil10(1+\beta_e)\rceil$,
  $0\le m\beta_s\le10^{-5}$.

By the variance test in [coupling.md](coupling.md) the centered physical
transfer norm at this stride is at most $1/\sqrt2$. The first regime
is deep in strong coupling. The second allows long electric memory
but requires a very small magnetic action per block. This leaves both
the isotropic continuum limit and the Millennium problem open.

## Construction

Take a free finite time strip first. Draw independent first slices
$x,z$ from its actual marginal. Write $q_x$ for the law of the
observed slice given $x$ and $q$ for its unconditional law. On the
observed slice choose product reference $\prod_i\nu_i$. For any
density $p$ integrate it against
$$
 \prod_i[\nu_i+t_i(\delta_{y_i}-\nu_i)]
$$
in commuting squarefree variables $t_i^2=0$, obtaining $G_p$.
The constant is 1, and every other coefficient depends only on its
index set and is separately centered in each corresponding coordinate.
These properties persist under products and inverses. Let brackets
sum coefficients after formal multiplication. Then $[G_p]=p(y)$.

Use the candidate conditional density
$$
 T_{xz}(y)=[G_{q_x}G_{q_z}/G_q].
$$
Its integral is 1. Averaging over $z$ cancels the denominator and
recovers $q_x$, and conversely. Only positivity needs proving.

Put $r=5/4$, $\|F\|_r=\sum_A r^{|A|}\sup |F_A|$, a submultiplicative
norm. For $K=\log G_{q_x}+\log G_{q_z}-\log G_q$ it suffices that
$$
 \sum_{A\ni i}r^{|A|}\sup|K_A|\le r-1
$$
for each $i$. Indeed $[\exp K]$ sums products over unordered disjoint
families of nonempty supports. For the sum $Z_B$ restricted to $B$,
isolate the support containing $i$ to get
$$
 Z_B/Z_{B-i}=1+\sum_{i\in A\subseteq B}K_A Z_{B\setminus A}/Z_{B-i}.
$$
Inductively all smaller deletion ratios are at least $1/r$, starting
with empty sum of products $Z_\varnothing=1$. The quotient in the sum
is thus at most $r^{|A|-1}$ by successive deletions. This proves the
same lower bound at $B$.

For a pinned or free strip let $\mathcal Z$ be its partition function
with the formal measures inserted only on the observed slice. Then
$G=\mathcal Z/\mathcal Z(0)$. Delete all interactions at observed
variable $i$ to get $\mathcal Z_0$, independent of $t_i$. If
$\|\mathcal Z/\mathcal Z_0-1\|_r\le D<1$ then the coefficients of
$\log G$ involving $i$ cost at most $D/(1-D)$ by expanding the log
of that ratio. We need $3D/(1-D)\le r-1$.

## Local proof at small couplings

Retain space-time links, fixing the first slice when needed. Divide
each remaining plaquette weight by its Haar mean, obtaining $1+f_p$
with $|f_p|\le b=.0011$ and zero integral in every free incident
link. The mean lies between 1 and $\cosh\beta$ by convexity and zero
mean half trace. Deviations are bounded by $e^\beta-1$ and $\tanh\beta$.
There are at most six factors per link of arity at most four.

For every subcollection of factors let $\mathcal E$ be expectation
with the formal measures normalized by its partition function.
For a test $F$ on $S$ separately Haar-centered on $C\subseteq S$,
induct on the number of factors to bound
$$
 \|\mathcal EF\|_r\le \|F\|_\infty M^{|C|+2|S\setminus C|},\qquad M=2.
$$
Bare integration costs $L=1+2r$ per link or $r$ when centered, giving
the base case. Delete all factors at a pivot in $S$, expand them
in subsets and integrate the pivot first. Use induction on the other
variables coefficient by coefficient. Each selected factor costs
at most $bM^3$ beyond the old support cost excluding the pivot.
Each fresh site touched once is centered and costs $M$, and each
touched repeatedly costs $M^2$, paid by two incidences. An old
centered site can lose centering at cost $M$. All untouched centering
survives. Isolated pivots can simply be integrated out.

Set $u=bM^3,\ \gamma=(1+u)^6-1$. For the denominator, singletons
are centered at the pivot, so the ratio differs from 1 in norm by
at most $D=6ru+L(\gamma-6u)<.071$. For the numerator the pivot
cost is at most $r+L\gamma$ if centered and $L(1+\gamma)$ otherwise.
Division costs at most $1/(1-D)$. Direct rational substitution gives
$r+L\gamma<M(1-D)$ and $L(1+\gamma)<M^2(1-D)$, closing induction.
The denominator estimate applies to every marked pivot and gives the
required log bound.

## Large electric coupling

On a free strip fix temporal gauge along each time line by Haar
changes of variables, preserving all spatial orbit observations.
Without magnetic weights each link is an independent electric walk.
At grid spacing $m$ the transition differs from Haar in sup density by
at most $\epsilon=.00021$. Indeed $a_j=I_{j+1}(\beta_e)/I_j(\beta_e)$
is the mean of $v$ with weight $e^{\beta_e v}(1-v^2)^{j-1/2}$.
Integration by parts gives $(2j+1)a_j=\beta_e E(1-v^2)\le
2\beta_e(1-a_j)$, hence $a_j\le e^{-1/(1+\beta_e)}$ for $j\ge1$.
The character tail is at most $\sum_{j\ge2}j^2e^{-10(j-1)}<\epsilon$.
The zero-coupling case is immediate.

Place the chosen slices and both ends on this grid. Attach an independent
uniform seed to each grid link to sample the electric bridge to its
next value, retaining the seed even if the value is pinned. Restore
the magnetic weights as functions of these sampled paths. Each grid
site meets two or fewer electric factors and at most $8m$ magnetic
factors of deviation $\le .000011/m$, each involving at most eight
sites and at most four marked sites. Mark only the observed grid
slice's link components, integrating seeds normally.

Repeat the induction without centering with costs $(M_i,L_i)$ equal
to $(A,7/2)$ on marked sites and $(B,1)$ otherwise, $A=4,B=23/20$.
The sum of incident deviations times other-site costs is bounded
respectively by
$$
 U_i=2\epsilon B+.000088A^3B^4,\qquad
 U_i=2\epsilon A+.000088A^4B^3 .
$$
Nonempty subsets cost at most $\gamma_i=U_i/(1-U_i)$ by the geometric
series. Thus $D_i=L_i\gamma_i<1/25$ and
$L_i(1+\gamma_i)<M_i(1-D_i)$ in both cases. This proves positivity.

Finally project triples to spatial gauge orbits. Send both distances
to the free ends to infinity at fixed spatial volume. The continuous
strictly positive orbit transfer on a compact space gives convergence
to the stationary pair by Perron theory. Take a weak subsequential
limit of triples. All pair constraints survive, including independent
endpoints.

## Coordinate stress tests

The prescription itself can fail. On a single square with independent
uniform orbit lifts every nonconstant coefficient needs the full loop,
so the result is $q_x+q_z-q$. At equal couplings 8 it is negative
near the two lowest endpoint traces and highest middle trace. In
[the earlier certificate](magnetic.md) the normalized pair density
there is at most the discrete extreme-label entry times $R^3$, less
than .30. A positive triple nevertheless exists by that certificate.

On an infinite-time free $\mathbb Z_2$ ladder at both couplings $\log3$
the minimum conditional orbit probabilities are approximately

| Squares | Link coordinates | Plaquette signs |
|---:|---:|---:|
| 2 | .00053594 | .00054240 |
| 3 | −.00240216 | .00001200 |
| 4 | −.00461706 | .0000002994 |

To reproduce, use masks of negative plaquettes and the Walsh matrix
$W_{xA}=(-1)^{|x\cap A|}$. The transfer up to scalar is
$3^{-|x|-|y|}\sum_A W_{xA}W_{yA}(4/5)^{2|A|+|A\triangle(A+1)|}$
where $A+1$ shifts positions by one. The exponent counts boundary
links. Enclose each Perron ratio $v_i/v_0$ by the extreme columnwise
ratios of rows $i,0$ of the 32nd power, then use $\mu\propto v^2$
and $P_{xy}=T_{xy}v_y/(Tv)_x$. Multiply Walsh moments on disjoint masks.
For raw links additionally forbid adjacency between the masks because
neighboring plaquettes share a vertical edge. Evaluate the formula
by triangular series inversion followed by Walsh inversion.

## A continuous SU(2) rescue with relative orientation

Take two adjacent squares with $\beta_e=14/5$, $0\le s=\beta_s\le10^{-6}$.
Write the three parallel path products $U_0,U_1,U_2$ of lengths
$1,3,3$. Use the two independent Haar coordinates $x_i=U_iU_0^{-1}$
before quotient by simultaneous conjugation. Use independent uniform
gauge lifts. In raw links the only possible nonconstant supports contain
cycles, since forest marginals are Haar. All cycles share a path.
Thus the formula is again $P_x+P_z-\mu$. In loop coordinates it adds
$$
 (P_{x,1}-\mu_1)(P_{z,2}-\mu_2)+(P_{z,1}-\mu_1)(P_{x,2}-\mu_2)
$$
where subscripts are one-loop marginals.

At $s=0$ put $k_j=I_j(2.8)/I_1(2.8)$ and $K_l=\sum j k_j^l\chi_j$.
The conditional density $H$ is the average over common conjugations
of $y$ of
$E_g[K_3(y_1gx_1^{-1})K_3(y_2gx_2^{-1})]$, $g\sim K_1\,d{\rm Haar}$,
by conditioning on the shared electric increment. At both endpoints
$(1,1)$ and middle $(-1,-1)$, $H=E K_3(-g)^2<.485$, giving a
negative raw expression on an open set. For this bound use the
character product rule $\chi_i\chi_j=\sum_{a=|i-j|+1,\,{\rm step}\ 2}^{i+j-1}
\chi_a$ and $E\chi_a(g)=a k_a$.

Fix one conjugation per endpoint, averaged independently at the end.
Each half trace is $g\cdot a$ for a unit four-vector $a$. Write $u,v$
for the scalar components of the two such vectors at one endpoint
and $w,t$ at the other. The individual expectations are $h(u)=K_4(u)$.
Let $C,C'$ be the covariances over $g$ at each endpoint. The loop
expression becomes
$$
 (h(u)+h(w)-1)(h(v)+h(t)-1)+C+C'.
$$
Uniform lower bounds are
$$
 h(u)\ge .991+.353u+.028u^2,\quad
 C\ge\min(.049uv,.051uv)-.083\sqrt{(1-u^2)(1-v^2)}-.05 .
$$
For $h$ retain dimensions through 3 using $\chi_3(u)=4u^2-1$.
For $K_3$ the linear term has coefficient $A=4k_2^3$. Up to a
constant the remainder is bounded by
$6 k_3^3+\sum_{j\ge4}j^2k_j^3<.071$. The diagonal covariance entries
of $g$ are $e=(1+3k_3)/4-k_2^2$ and three copies of $d=(1-k_3)/4$.
Then $.049<A^2e<.051$ and $A^2d<.083$. Bound transverse dot products
from below by minus the product of lengths. The covariance error is
at most $2(.289)(.071)+.071^2<.05$. For these numerical inequalities
use the Bessel enclosures of [magnetic.md](magnetic.md), truncating
$K_l$ at dimension 6 with a geometric tail. Squaring $K_3$ costs at
most four times its omitted tail since both kernels are below two.

A reproducible integer check for the remaining orientation bound uses
20 intervals per variable, indexed by lower endpoints $i/10$.

```python
from itertools import product
from math import isqrt
grid = range(-10,10)
h = {i:991000+35300*i+280*i*i for i in grid}
w = {i:isqrt(1000000-10000*min(abs(i),abs(i+1))**2)+1 for i in grid}
c = {}
for i,j in product(grid,repeat=2):
    p = min(a*b for a in (i,i+1) for b in (j,j+1))
    c[i,j] = min(49*p,51*p)*10000-83*w[i]*w[j]-50000000
bound = min((h[i]+h[k]-10**6)*(h[j]+h[l]-10**6)+1000*(c[i,j]+c[k,l])
            for i,j,k,l in product(grid,repeat=4))
assert bound == 56321869400
```

The lower polynomial increases and exceeds $1/2$, so the box minimum
uses its left endpoints. Transverse lengths round up. The resulting
lower bound exceeds .055.

Finally $.06<H<3.1$ from $|K_3-1|<.752$. For magnetic half-weight
$e^{-s}\le M\le e^s$, take $H(M^2g_0)=\lambda g_0$, $\max g_0=1$.
The common Haar part of $H$ contracts oscillation by factor .94.
Using $\lambda\ge e^{-2s}$ and
$\operatorname{osc}(M^2g_0)\le e^{-2s}\operatorname{osc}g_0+e^{2s}-e^{-2s}$
gives $1-\min g_0\le(e^{4s}-1)/.06$. Thus $W=M^2g_0$ has max/min
ratio $R<1.00008$, $R^2-1<.00015$. Conditional density is
$H(x,y)W(y)/(HW)(x)$ and joint density proportional to $H W(x)W(y)$.
The raw expression changes by less than .0007 and each one-loop
difference by less than .0003, staying below 1 in absolute value.
The two added products change by less than .0012. Both signs survive.

The next test is whether independent Haar holonomies chosen after
fixing a maximal tree can sustain positivity on larger non-Abelian
graphs. A coordinate failure alone says nothing about nonexistence
of other common-neighbor couplings.
