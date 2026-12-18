# E56. Switching is exact, but the switching weight is unbounded

[E54 cancellation](E54-winding.md) · [Exact sheet sums](check_switch.py) · [Parity](E57-parity.md) · [Residual](E58-residual.md)

Neon's proposed change of measure works. Its suggested pointwise
upper bound fails even on a connected support carrying one unit
of horizontal current. This matters because a proof using $q$ as
an acceptance probability would need that bound.

## 1. Which statements hold?

Take the E54 torus, project the disconnected pair and the vertical
double cover onto the same $L\times L$ base. Expand each edge
with directed complex charges and neutral real copies as in Neon's
report. Keep each projected edge type and multiplicity. Denote
this data by $K$. Distinguish the copies with labels. Sum over
which sheet each edge starts on. It arrives on that sheet unless
it crosses the vertical seam on the connected cover, when it
arrives on the other sheet.

At each lifted vertex require equally many arriving and departing
charged edges, say $d$ each, and $2m$ neutral incidences. Its weight
is the spherical integral
$$
 I(d,m)=E[(1-s^2)^d s^{2m}]=
 \frac{2^d d!(2m-1)!!}{(2d+2m+1)!!},\qquad s\sim U[-1,1].
$$
Sum the products of these weights over feasible sheet assignments
to get $U(K),S(K)$ for the disconnected and connected geometries.
The common base coefficients include inverse multiplicity factorials.
The labelled sums then reproduce exactly the binomial factors for
splitting each edge type. Any feasible cover projects to balanced
charges and even neutral degrees, so assigning everything to one
sheet gives $U>0$.

Let $q=S/U$, and take expectation under the disconnected law.
The projected horizontal winding $X$ is the same function of $K$
in both geometries. It has zero mean. Consequently
$$
 E q=P=\frac{Z(L,2L)}{Z(L,L)^2},\qquad
 B_1=\frac{\operatorname{Cov}(q,X^2)}{2P}.
$$
The two-sheet current on the disconnected pair is the sum of
independent centered currents. The twist normalization here is
$B_1=Y(L,2L)/2-Y(L,L)$.

* Odd total vertical charged winding or odd neutral seam count
  forces $q=0$. Sum charge conservation or neutral parity on one
  sheet. The same obstruction applies separately on components.
* If **every cycle of the occupied support** crosses the seam
  evenly, the seam bit is a vertex coboundary. Relabel sheets by
  that vertex bit to prove $q=1$. This is stronger than zero
  **net** winding per component. On a vertical length-five ring
  with one charge in each direction on every bond, net winding
  vanishes but the exact sum gives $q=80525/83651$.
* A vanishing $1-q$ on a set of graphs alone does not prove
  cancellation of all terms attached to those graphs in a
  normalized covariance. E54 uses connected coefficients.

## 2. A square-lattice example with $q=695/681$

Use coordinates modulo $L\ge5$. Put $J=(2,1)$, $K'=(2,2)$,
$A=(1,1)$ and $B=(3,2)$. Use two labelled charged copies
$J\to K'$ and two directed return arcs
$$
 K'\to(1,2)\to A\to J,\qquad K'\to B\to(3,1)\to J.
$$
Join $A$ and $B$ by two neutral paths with no common interior
vertices. Each crosses the vertical seam once. For the following
waypoints fill in all intervening lattice sites on straight runs,
using the seam at the indicated $0\to L-1$ steps:

* $A,(1,0),(1,L-1),(1,4),(4,4),(4,2),B$.
* $A,(0,1),(0,0),(0,L-1),(0,3),(3,3),B$.

Omit coincident waypoints. No other bonds are occupied. Both odd
winding obstructions vanish. Along each return arc the charged
sheet is constant. At $A$ and $B$ parity forces both neutral
legs to be on the same local sheet. The neutral sheet agrees at
the two endpoints in the disconnected case, and is opposite in
the connected case.

For fixed return sheets, the weight at the two junctions is $a^2$
if they agree and $2b^2$ if they differ, where
$$
 a=I(2,0)=8/15,\qquad b=I(1,0)^2=4/9.
$$
The factor two counts assignments of the two labelled forward
copies. At each endpoint a charged and neutral pair on the same
sheet has weight $c=I(1,1)=2/15$, versus
$d=I(1,0)I(0,1)=2/9$ on different sheets. Sum the two return
bits for a fixed neutral bit at $A$. All interior and remaining
common factors cancel, leaving
$$
 q=\frac{2cd\,a^2+(c^2+d^2)2b^2}
         {(c^2+d^2)a^2+2cd\,2b^2}
   =\frac{695}{681}>1 .
$$
The difference of numerator and denominator is
$(2b^2-a^2)(c-d)^2>0$. The two junctions favor opposite return
sheets through the multiplicity of assignments.

## 3. Exponential growth even at $X=1$

Take $L\ge6$ and add one directed horizontal ring at height five.
At crossings with the two neutral paths, each species has one
continuation, so its sheet cannot change there. The neutral sheets
at the two crossings agree with each other, both on the segment
after the seam. For a fixed horizontal ring sheet the sum of the
two possible neutral bits supplies the common factor $c^2+d^2$
after summing the original return choices. This does not affect
the ratio. The graph is connected, $X=1$ and $q=695/681$.

Put $m$ disjoint translates of the original construction at
horizontal offsets $0,5,\ldots,5(m-1)$ for $L\ge\max(6,5m)$
and use **one** common horizontal ring. Conditional on its sheet,
the same computation factors over the $m$ copies. Therefore
$$
                  X=1,\qquad q=(695/681)^m .
$$
The [checker](check_switch.py) sums assignments from local vertex
constraints without the junction formula, including a pair of
copies on a $10\times10$ torus. Run `python3 -B -W error check_switch.py`.

This refutes unrestricted coefficientwise domination for the
specified charged and neutral data. It does not refute aggregate
bounds after summing over colors, nor the sign of the parity term.
It does not use the reflection-symmetric special case.
