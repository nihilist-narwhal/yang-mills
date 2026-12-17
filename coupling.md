# Can the same neighbor be compatible with two independent slices?

[Proof map](proof-map.md) · [Protected bit](surviving-bit.md) · [Electric construction](midpoint.md) · [Interacting tests](magnetic.md)

## 1. The strongest erasure test

Let $J$ be the symmetric vacuum pair law at time stride $m$ from
[surviving-bit.md](surviving-bit.md), with marginal $\mu$ on spatial
gauge orbits. Write $P_y$ for the law of $X$ given $Y=y$. Seek a
triple $(X,Y,X')$ with
$$
 (X,Y)\sim J,\qquad (X',Y)\sim J,\qquad (X,X')\sim\mu\otimes\mu. \tag{1}
$$
This is a classical coupling problem. Sample $Y$ given the input,
then sample $X'$ given both. Every input absolutely continuous
with respect to $\mu$ produces exactly $\mu$ on the output alone.
The first two pair constraints apply at equilibrium. The observer
cannot retain $Y$. There is no assertion of locality of the operation
or quantum decoupling of a reference.

For every centered real $f$ of unit norm,
$$
 4\|Pf\|_2^2
 = \|E[f(X)+f(X')\mid Y]\|_2^2 \le 2.
$$
Thus (1) at physical stride $ma\le T$ bounds the corresponding
excitation energies below by $\log(2)/(2T)$, using the normalized
positive transfer operator. The argument works on a symmetry quotient
if only the invariant subspace is wanted. For the center quotient,
simultaneous twist symmetry permits sampling the full $Y$ given its
orbit and then each endpoint lift conditional on that $Y$ and its
own orbit according to $J$. This retains independence **on the quotient**.
Passage to a physical result requires uniformity, the constructed
limit, and totality in the intended sector. These remain open.

On compact spaces an exact dual test for (1) is
$$
 2\int h\,dJ\le
 \int\max_y[h(x,y)+h(x',y)]\,d\mu(x)d\mu(x')
$$
for all real continuous $h$. Indeed the attainable averages of the
two neighbor marginals form a compact convex set for fixed independent
endpoints. Its support function is half the right hand side by choosing
a maximizing neighbor (a finite net suffices in the limit on compact
metric spaces). Separate if necessary, then symmetrize the endpoints.
Independent products of feasible triples work in every volume.

## 2. The best possible erasure of one prescribed event

Fix $A$ of mass $0<p<1$, write $\alpha(y)=P_y(A)$, and encode
messages by conditioning the input on $A$ and its complement.
Keep the first two constraints of (1). The smallest TV distance
between output laws, allowing the update to depend on $A$ and the
observer to use *any* test, equals
$$
 \boxed{\frac{\sup_B\{\int(\alpha(y)+P_y(B)-1)_+\,d\mu(y)-p\mu(B)\}}
 {p(1-p)}}. \tag{2}
$$
In particular the decoder can choose an event different from $A$.
For an independent redraw conditional on $Y$, replace the positive
part by $\alpha(y)P_y(B)$. This redraw gives operator $P^2$.
For a uniform binary spin with correlation $0\le r\le1$ the two
distances are $(2r-1)_+$ and $r^2$ respectively.

**Proof.** Choose the joint mass $R(dy,dx')$ carrying bit $A$.
It must lie between zero and $J(dy,dx')$ with $Y$ marginal
$\alpha\mu$. These conditions suffice by drawing the original $X$
given $Y$ and the bit. The TV numerator is the excess mass of
$R_{X'}$ over $p\mu$. In a finite network maximize the amount sent
from a source through $Y$ and $X'$ to a sink with successive
capacities $\alpha\mu,J,p\mu$. Any missing row mass can be placed
in residual edge capacity, paying at most the shortfall as excess.
Conversely trimming excess from any allocation gives a flow.
For sink edges on the source side indexed by $B$, minimizing the
cut over $Y$ costs
$$
 p\mu(B)+\int\min(\alpha(y),1-P_y(B))\,d\mu(y).
$$
Subtract from $p$ and use max flow–min cut.

For standard Borel spaces the displayed lower bound follows directly
by inclusion-exclusion at each $y$. For the upper bound use the weak-star
compact set $0\le dR/dJ\le1$. Impose finitely many row mass equalities
and finitely many output excess inequalities for events, with the latter
bounded by the numerator of (2). Refine to finite partitions on each
side. The finite optimum is bounded above by the claimed value by
Jensen on each row cell. Lift the allocations as constant fractions
on the product cells. Compactness gives all event tests at once.

## 3. Rare events reveal a limitation

For standard Gaussian pairs with correlation $r\ge0$, (1) holds
precisely for $r\le1/\sqrt2$. Take independent standard normals
$X,X',Z$ and $Y=r(X+X')+\sqrt{1-2r^2}\,Z$. The converse follows
from the linear test in §1.

For $1/\sqrt2<r<1$ the transfer still has a gap (Hermite eigenvalues
$r^k$), yet (2) tends to one on $A=\{X>L\}$. Choose $a<r$ close to
$r$ and $b>0$ small so $ra-b>s=\sqrt{1-r^2}$. Given $A$, the
probability of $Y<aL$ vanishes. For **every** update,
$$
 \Pr(Y\ge aL,X'\le bL)\le\Pr(X'-rY\le -(ra-b)L)=o(\Pr(A)).
$$
Hence $X'>bL$ detects the bit with vanishing error. The ordinary
redraw has this problem at every $r>0$ since its input-output
correlation is $r^2$. A failure at one stride leaves longer strides
open. Universal erasure is a demanding sufficient target.

[Check the finite cut against an independent LP and evaluate the
Gaussian bound](check_coupling.py). The event test concerns conditional
laws. The universal construction (1) also handles the more general
wavefunction encodings of [E18](surviving-bit.md).
