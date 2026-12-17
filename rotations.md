# Continuous rotations cost information even after nonlinear path selection

[Joint control](joint.md) · [Earlier linear tests](walls.md#6-arbitrarily-many-paths-through-narrow-sections)

**Finite SU(2) Wilson result.** The local detour trick of the
[control](joint.md#5-where-this-construction-exploits-a-loophole)
suggests converting a bundle of links into one reliable transport
by a nonlinear decision in each layer. Here is an obstruction
for a precise class of such decisions on the actual Wilson
lattice. It uses no construction or scaling assumptions.

## 1. Statement

Choose disjoint nonempty groups of links $S_i$ of sizes $M_i$,
with **no plaquette meeting different groups**. Parallel layers
of links along one coordinate crossing different coordinate
planes are an example, including adjacent planes. Fix all
remaining links $Y$. Within each group orient the links as
desired, and multiply on the left and right by fixed frames,
possibly functions of $Y$. Write the resulting links as $V_{ij}$.
For instance use fixed transverse connectors to put the crossing
links in common endpoint frames. Set
$$
   h_i=V_{i1},\qquad z_i=(h_i^{-1}V_{ij}:j>1),\qquad
   D=(Y,(z_i)_i),\qquad b_i=1+\beta M_i.
$$
We even reveal all the relative labels in $D$. Conditional on
$D$, take an ordered product
$$
               W=A_0 h_1^{\pm1}A_1\cdots h_l^{\pm1}A_l,       \tag{1}
$$
where the order, inversions and $A_i\in SU(2)$ are arbitrary
measurable functions of $D$. This includes any choice from
parallel routes according to their relative products, or any
measurable rule with $f(gV_{i1},\ldots,gV_{iM_i})=g f(V_i)$,
since such a rule is $h_i f(1,z_i)$. Choices can use all
relative labels jointly. A local operation may be discontinuous.

For normalized Haar $dg$ and any two distinct indices $u,v$,
the conditional density satisfies
$$
  \boxed{\displaystyle
    \|p_{W\mid D}-1\|_\infty\le
       C (b_u b_v)^{3/4}
       \exp\left[-c\sum_{i\ne u,v} b_i^{-1}\right].}           \tag{2}
$$
The bound is uniform in $D$. When the right side $\epsilon$
is below one, any square-integrable reading $G(W,D)$ with zero
Haar mean in $W$ for each $D$ has
$$
          \|E[G\mid D]\|_2\le
         \epsilon(1-\epsilon)^{-1/2}\|G\|_2.                    \tag{3}
$$
This follows by Cauchy–Schwarz against $p-1$ and $p\ge1-\epsilon$.
It bounds correlation with any unit test of $D$, such as a
starting prediction if the groups avoid the starting slice
and the pin. For an arbitrary reading subtract its Haar average
first. The retained average may itself convey information.

For $l$ of order $1/a$, logarithmic running and $M_i\le M$,
(2) tends to zero for $M=o(a^{-1}/\log^2(1/a))$. In particular
a fixed-width bundle cannot defeat the estimate by a better
choice of one representative. For a single simple line use
a plaquette-independent subset of at least $l/19$ links as
singleton groups and absorb everything else in the $A_i$.
Every nonconstant harmonic of the ordered product is covered.

## 2. One group cannot encode an exact rotation

Conditional independence over groups holds because of the
plaquette restriction. Product Haar in a group becomes product
Haar on $(h_i,z_i)$ by left invariance. Thus given $D$ the
$h_i$ are still independent. Each conditional density $p_i$
is smooth and positive. For a unit imaginary quaternion $X$,
$$
  \left|\frac{d^2}{dt^2}\log p_i(e^{tX}h)\right|\le C b_i.
$$
Indeed at most $6M_i$ plaquettes depend on the group. Each
is a half trace of a product of four unit factors with at most
four occurrences of the varying rotation or its inverse, and
its second derivative is bounded by 16. The chart normalization
is constant along the orbit. A ball of radius $c b_i^{-1/2}$
at a maximizer then gives $\|p_i\|_\infty\le C b_i^{3/2}$.

For $g$ within radius $r=c_0 b_i^{-1/2}$ of the identity,
the divergence $D_{\rm KL}(p_i\Vert (L_g)_*p_i)$ is bounded
by $C b_i r^2$. Expand the shifted log density. The integrated
first derivative vanishes by Haar invariance. Choose $c_0$
small. Pinsker gives overlap at least $1/2$ between the two
laws, uniformly over these $g$.

For a nontrivial irreducible unitary representation $\pi$,
unit vector $w$ and $m=\int\pi(h)w p_i(h)\,dh$, put
$V=1-\|m\|^2$. The translated law gives mean $\pi(g)m$
and the same variance. Integrate the elementary squared
triangle inequality against the common part of the two laws:
$$
                        \|m-\pi(g)m\|^2\le 8V .
$$
Average over axes for the angle $r$. The normalized character
of the dimension-$n$ irreducible, $n\ge2$, is
$\sin(nr)/(n\sin r)$. Uniformly its deficit from one is
at least $c r^2$. For $nr\le2$ average $1-\cos(jr)$ over
$j=-(n-1),-(n-3),\ldots,n-1$ and use the quadratic lower
bound there. For $nr>2$ use $1/(n\sin r)\le r/(2\sin r)$.
Schur's lemma now gives $V\ge c r^2\|m\|^2$. Taking the
supremum over $w$ proves
$$
                   \|\widehat p_i(\pi)\|_{\rm op}
                                 \le e^{-c/b_i}.              \tag{4}
$$
The gain is inverse in $1+\beta M_i$, uniformly even at
arbitrarily high representation index.

## 3. Composition

For each nontrivial representation multiply the Fourier
matrices. Fixed group elements are unitary, and inversion
takes adjoints. In the trace in Fourier inversion use the
Hilbert–Schmidt norms of factors $u,v$ and operator norms
for all others. Sum with representation dimension weights
using Cauchy–Schwarz and Plancherel. The sum is bounded by
$$
 \|p_u\|_2\|p_v\|_2\exp[-c\sum_{i\ne u,v} b_i^{-1}].
$$
The density maximum bound gives (2) and justifies absolute
summation. This also proves the claim for $D$-dependent order
and frames, by doing the entire computation at fixed $D$.

**What escapes the one-product argument.** For example, two ordered paths can carry
their relative holonomy. Conditioning on all the relative
labels does not make the two products independent. In fact,
if they differ only in the last group by a right factor $z$,
then $W_1^{-1}W_2=z$ exactly, however close both marginals
are to Haar. A decoder may also choose a frame with information
from past absolute rotations, or preserve a discrete label
under a smaller symmetry. The orientation bound cannot be
iterated on those data without a new argument. Sections 4–5 treat a subclass of two-product readings.

## 4. Two ordered products with repeated differences

There is a partial answer to the joint problem. Conditional
on $D$, use the same group order and common left action at
every step. Absorb the first choices into $h_i$ by right
multiplication by fixed frames. Study
$$
            W_1=\prod_{i=1}^l h_i,\qquad
            W_2=\prod_{i=1}^l (h_i z'_i).
$$
Here $z'_i$ is the relative element between the choices, fixed
given $D$. Both choices can depend on the full relative data.
The estimates for each $h_i$ survive right multiplication.
Let $s_i=\sqrt{1-(\operatorname{Re}z'_i)^2}$ and
$b=\max b_i$. The sine vanishes for either central element.

**Middle of the product.** For every nontrivial irreducible
representation of $SU(2)^2$ the Fourier matrix of any consecutive
subproduct $[j,k]$ has norm at most
$$
            \exp\left(-\frac c b\sum_{i=j}^{k-1}s_i^2\right).  \tag{5}
$$
Indeed in the block $\pi\otimes\sigma$ each step is
$P_i Z_i$ with $P_i=E[\pi(h_i)\otimes\sigma(h_i)\mid D]$ and
$Z_i=I\otimes\sigma(z'_i)$. On the diagonal group, $P_i$
fixes the invariant subspace and preserves its orthogonal
complement with norm at most $e^{-c/b}$ there by (4). If
there is no invariant, this already suffices. Otherwise the
two representations are dual, of common dimension $n\ge2$.
The invariant space is a line spanned by a unit vector $v$
corresponding to the identity matrix divided by $\sqrt n$.
With $Q$ its orthogonal complement projection,
$$
 \|QZ_i v\|^2=1-|\chi_n(z'_i)/n|^2\ge c s_i^2 ,
$$
where $\chi_n$ denotes the character at **dimension** $n$.
Use the character formula of §2 at the angle to the nearer
center element, now in $[0,\pi/2]$. For $nr>2$ the absolute
ratio is at most $\pi/4$, and below that threshold it is
positive with the quadratic deficit.

For any unit $x$, the squared loss through $P_i Z_i P_{i+1}$
is at least $c b^{-1}(\|Qx\|^2+\|QZ_iP_{i+1}x\|^2)$.
Either $\|Qx\|\ge\|QZ_i v\|/4$ or the second norm is at
least $\|QZ_i v\|/2$ by decomposing $x$ along the line.
Use disjoint pairs of steps of whichever parity captures
more of the sum. This proves (5). In particular the loss is
uniform over the harmonic index even in the relative channel.

**Two smoothing triples.** Suppose $[u,u+2]$ and $[v,v+2]$
are disjoint ordered triples with $s_u,s_{u+1},s_v,s_{v+1}$
all at least $\delta>0$. For the joint conditional density
relative to product Haar,
$$
 \boxed{\displaystyle
 \|p_{(W_1,W_2)\mid D}-1\|_\infty
 \le C b^9\delta^{-4}
      \exp\left(-\frac c b\sum_{i=u+3}^{v-2}s_i^2\right).}    \tag{6}
$$
An empty middle has zero sum. To see the smoothing, first
replace the three rotations of a triple by independent Haar
variables. Their cumulative products $g_1,g_2,g_3$ are also
independent Haar. The first output is $g_3$ and the second
times its inverse is
$$
    (g_1 z'_u g_1^{-1})(g_2 z'_{u+1}g_2^{-1})
                           (g_3 z'_{u+2}g_3^{-1}).
$$
Given $g_3$, the first two factors are independent class
measures. By Schur's lemma and Plancherel, the squared
$L^2$ norm of their convolution is at most
$\sum_{n\ge1}n^2/(n^4\delta^4)\le C\delta^{-4}$.
Thus the joint Haar-input density has norm at most
$C\delta^{-2}$. The actual triple law is dominated by
$C b^{9/2}$ times that law by §2. Use the two triple densities
as the Hilbert–Schmidt factors in §3 on the product group,
and (5) on the intervening steps. This proves (6).
For central relative choices throughout, $W_2=\pm W_1$,
so a hypothesis of genuine differences is indispensable.

## 5. Actual parallel choices in bounded Wilson sections

Suppose $2\le M_i\le M$ with $M$ fixed, and each rule picks
two **distinct** members of the framed list $V_{ij}$ in every
section. The choices may depend on $D$, but the initial list
of frames is fixed given $Y$. Keep the order of sections fixed.
On an event of probability $1-C_M e^{-c_M l}$, simultaneously
for all such rules and sufficiently large $l$, (6) gives
$$
 \|p_{(W_1,W_2)\mid D}-1\|_\infty
 \le C_M(1+\beta)^{11}
                    \exp[-c_M l/(1+\beta)^2].                 \tag{7}
$$
For any pair, condition on all links except the second.
Its density is bounded by $C(1+\beta)^{3/2}$ by §2 with
one link. The set within sine distance $\delta$ of either
center relative to the first has Haar volume $O(\delta^3)$.
A union bound therefore makes a whole section good for all
pairs with probability at least $0.99$ given $Y$, taking
$\delta=c_M/\sqrt{1+\beta}$. Good sections are conditionally
independent given $Y$, and goodness is measurable from $D$.
Except with exponentially small probability each outer
quarter contains a good triple (test disjoint triples),
and the middle half contains at least $l/4$ good sections
by a Bernoulli tail bound, adjusting integer roundings.
This proves (7). With logarithmic running and physical
length, it tends to zero. Equation (7) is a high-probability
conditional bound. Unbounded tests concentrated on exceptional
relative labels require separate control.

**Revised boundary of the argument.** A pair of routes that
differ in every bounded section cannot retain a new signal
in these two ordered products beyond their relative labels.
The labels themselves have been revealed, not estimated.
Their joint law can carry gauge-invariant information. For
more than two products, a diagonal invariant space can have
dimension greater than one. Neither case is controlled by
the one-dimensional invariant-line argument above.
