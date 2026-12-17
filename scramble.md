# A slow response has a bounded second moment of remote sensitivity

[Map](proof-map.md) · [Whole-box updates](redraw.md) · [Thin rotations](rotations.md) · [Checks](check_scramble.py)

A common exterior color vector can turn quadratic information
into linear information [in a Wilson box](anchor.md). How could
a persistent prediction use such a vector? The positive terms
dropped in the localization proof constrain the **change** in
the prediction under one redraw. This works even if that change
has tiny norm before normalization.

## 1. The mixed estimate

Use $D_y=I-P_y$ for a conditional redraw of side $b\ge2$,
$d\nu=dy/b^4$ and $L=\int D_y\,d\nu$ as in [redraw.md](redraw.md).
Use either an ordinary real $u$ or a family $u_s$ with the inner
product integrated against $2\,ds$ on $[1,\infty)$. Write
$$
 H_y=D_y u,\quad G=\int\|H_y\|^2d\nu(y)>0,\qquad
 \epsilon=\|Lu\|^2/G .
$$
For the integrated test $u_s=e^{-sL}f$, $G=W_b$ and
$\epsilon\le J_b\delta^2/W_b$ by [the energy budget](redraw.md#6-a-two-copy-version-without-spectral-projection).
Let $d(y,z)$ be periodic sup distance. For $R=Nb$ less than
half each period, $N\ge 2$,
$$
 \boxed{\ \iint_{d>b+1}\min\{(d/b)^2,N^2\}
     \|D_z H_y\|^2\,d\nu(z)d\nu(y)
        \ \le\ (C_b+N^2\epsilon)G,\quad
             C_b=\frac{32\pi^2}{3}(1+1/b)^6 .\ }               \tag{1}
$$
This is a weighted sum over all remote updates, with no factor
counting the volume. It uses only the range of the interaction.

**Proof.** Translate the product of first Dirichlet cosines
supported on a cube of side $R$, with amplitude $\sqrt2$ per
coordinate. Call the weights $w_x(y)$ and put
$M(y,z)=\int w_x(y)w_x(z)\,dx/R^4$. Then $M(y,y)=1$ and
$$
 \iint (1-M)\langle H_y,H_z\rangle d\nu(y)d\nu(z)
 =\|Lu\|^2-\int\left\|\int w_x(y)H_y d\nu(y)\right\|^2 dx/R^4 .
$$
For $d>b+1$ the projections commute, so the inner product is
exactly $\|D_z H_y\|^2$. For the other pairs bound its absolute
value by the half sum of squared norms. The contribution in
absolute value is at most $C_b G/N^2$ by the directional
derivative and row integral in [redraw.md §3](redraw.md#3-the-cost-of-localizing-a-whole-box-update)
with taper side $R$.

For $v=d/R\le1$ one coordinate overlap is
$(1-v)\cos(\pi v)+\sin(\pi v)/\pi$ and all others lie in
$[0,1]$. Its deficit is at least $v^2$. Indeed the derivative
of the deficit minus $v^2$ is
$v[\pi(1-v)\sin(\pi v)/v-2]$ with the bracket strictly decreasing
from a positive to a negative value, and the difference vanishes
at both endpoints. For $v\ge1$ the overlap is zero. Multiply
the identity by $N^2$ and discard the localized square.

## 2. Scramble many remote regions at once

For each $y$, pick any deterministic collection of sets of free
links $S_i(y)$, each in a cube of side $b/2$ centered at $z_i$.
Require centers at least $2b$ apart and at least $(N+1)b$ from
$y$, with the same $N$ as in (1). They may also be chosen using
the fixed pin, by conditioning on it first. Put $S=\bigcup_i S_i$,
and let $P_S$ condition on everything outside $S$, including the
pin. Then
$$
           \int\|H_y-P_S H_y\|^2 d\nu(y)
               \le 16(C_b/N^2+\epsilon)G .                    \tag{2}
$$
Indeed conditionally the sets have product law because no
plaquette meets two. Variance tensorization bounds the left by
the sum of the individual losses. Every side-$b$ cube centered
within $b/4$ of $z_i$ contains $S_i$, so the larger redraw costs
at least as much. These neighborhoods have $\nu$-measure $1/16$,
are disjoint, and have $d(y,z)\ge Nb$. Apply (1).
For independent resampling of the whole mask the squared change
has twice this bound. No assumption of independent color
components enters (2).

**Application to a thin color reference.** In the integrated
inner product over $y$, field, and any update time, let $Z_y$
be any test of norm one. Suppose its conditional expectation
given all but a mask as above has norm at most $\eta$. Then
$$
 \frac{|\int\langle H_y,Z_y\rangle d\nu(y)|}{\sqrt G}
             \le 4\sqrt{C_b/N^2+\epsilon}+\eta .               \tag{3}
$$
Split off $P_S H_y$ and use Cauchy. The estimate is uniform over
the tests, so it also controls the projection onto any subspace
with this conditional bound.

For example take a fixed remote segment inside a single
half-size cube with a plaquette-independent collection of
links in sequence. Let $W$ be their ordered product with
arbitrary outside-dependent connectors, order and inversions.
Take $Z_y$ to be a function of $W$ and the outside with zero
Haar mean in $W$. By [rotations.md (2)–(3)](rotations.md#1-statement),
for $l$ singleton links one may take
$\eta=e_l/\sqrt{1-e_l}$ when
$e_l=C(1+\beta)^{3/2}\exp[-c(l-2)/(1+\beta)]<1$.
The grouped version holds by conditioning further on the
relative labels and using conditional Jensen. Thus a component
which changes sign or direction with a single long adjoint
transport through such a remote segment has vanishing normalized
overlap in the successive regime $l\asymp b$, logarithmic running,
small $\epsilon$, large $N$. The bound applies to arbitrary
nonlinear processing of that output after removing its Haar
average. An adaptively chosen mask that depends on hidden links
is not justified by this proof.

## 3. Why a common direction may still survive

For a Haar rotation $R$, fixed vectors $a,v,w$ satisfy
$$
 E[(a\cdot Rv)(a\cdot Rw)]=|a|^2(v\cdot w)/3 .
$$
Each separate factor has zero mean. In their product the whole
right side survives. More generally (2) controls dependence on
one simultaneous redraw of separated regions. A redundant
direction could be reconstructed from the complement of any
one mask, or could be encoded directly on the fixed pin.
The estimate does not localize $H_y$ to a ball. To replace an
entire distant exterior one would need to control the cumulative
loss from successive updates. This is the point where a replica
argument might improve the estimate.

Run `python3 -B -W error check_scramble.py` for a finite spin-chain
check of the commuting cross term, translated square identity
and simultaneous resampling bound. The numerical test uses
discrete translations. The proof above uses continuous centers.
