# Which readings actually need the field?

[Proof map](proof-map.md) · [Noise thresholds](noise-loops.md) · [Checks](check_sparse.py)

**The question in words.** Could two different distant physical
conditions produce practically the same noisy short traces? Trying
to line up every microscopic link in both copies can cost too much.
First generate the part of the readings that needs no field. Only
then line up what remains. This changes which color frames have to
agree.

* 🟢 **Wilson result.** An exact representation of all the noisy
  measurements uses a sparse random set of short loops. The chance
  a specified collection is all requested is exponentially small in
  its size. The base tends to zero, even for slowly shrinking noise
  with $\beta\sigma\to\infty$. The exceptional-field test used to
  choose the set is itself field dependent.
* 🟢 **Comparison result.** With independent isotropic link errors
  around a smooth SU(2) background, all noisy short traces together
  lose the background. For a flat winding twist the error is
  exponentially small. One natural coupling instead has diverging
  squared cost.
* 🔴 **Wilson wall.** Can we couple the *joint* readings on these
  scattered sets for two distant conditions at small total cost,
  including the cost of selecting the sets? A final example shows
  why their disconnected geometry alone cannot answer this.

## 1. An exact way to omit readings

Use the squares and six-link traces of [relative.md §1](relative.md),
with one independent $N(0,\sigma^2)$ error per distinct scalar.
Let $f_q$ denote that Gaussian density shifted by $q$. Fix
$0<h<1$, $0<\eta<1$. For $1-h\le q\le1$, put
$$
 b(y)=(1-\eta)\min(f_1(y),f_{1-h}(y)),\qquad
 p=1-\int b=1-(1-\eta)2\Phi(-h/(2\sigma)).
$$
Here $\Phi$ is the standard normal distribution function. The
minimum over the interval occurs at an endpoint. Thus
$$
       f_q=(1-p)\,b/(1-p)+p\,g_q,\qquad g_q=(f_q-b)/p .
$$
At an ordinary site, flip an independent coin of success probability
$p$. On failure use the common density $b/(1-p)$, without looking up
the trace value. On success use $g_q$. At an exceptional site
$1-q>h$, always use $f_q$. Toss all coins independently of the field.
This exactly realizes the original conditional product channel.

It is legitimate to give the decoder an extra label at each position
saying common, residual or exceptional. Call this array $A$, with
$S(A)$ the positions of the last two types. **Deciding whether a
site is exceptional still accesses the field.** Its information
cannot be charged as an independent coin. For example the many
common labels also certify the absence of exceptions there.

The residual density retains quantitative smoothness. Namely
$$
 \int(\partial_q g_q)^2/g_q\le 1/(p\eta\sigma^2)
$$
by $f_q-b\ge\eta f_q$ and Gaussian Fisher information. In the
convention $H^2=\int(\sqrt f-\sqrt g)^2$, integrating the derivative
of the square root and using Cauchy–Schwarz gives
$H^2(g_q,g_{q'})\le (q-q')^2/(4p\eta\sigma^2)$.
For exceptional sites the same bound holds without $p\eta$.
In products the squared Hellinger distances add as an upper bound,
and total variation is at most $H$. Keeping the slack $\eta$
avoids a singular denominator at the common envelope.

## 2. How sparse is the Wilson experiment?

Use the four-dimensional isotropic SU(2) Wilson law with periodic
even dyadic side $N\ge\max(8,\log\beta)$ as in [box.md](box.md).
Use one spatial cut or two distinct cuts. Join two measured loops
if their supports share a vertex. The graph degree is absolutely
bounded. One can instead join loops within any fixed lattice
distance, with changed constants. The following estimate holds
uniformly over any fixed set $J$ of sensors:
$$
 \Pr(J\subset S(A))\le (p+C\exp(-c\beta h))^{|J|}.             \tag{1}
$$

**Proof.** Write $V(P)=1-s(P)$ with $s$ the real half trace.
For unit quaternions $V(PP'^{-1})=|P-P'|^2/2\le2(V(P)+V(P'))$.
Thus each exception requires one of at most two elementary faces
with $V>h/4$. A face can witness at most a fixed number of
exceptions. For $k$ specified exceptions union bound over
$\le2^k$ witness lists. In each list at least $c_0 k$ faces are
distinct. Select a fixed fraction with the same plane and the
same parity vector of their lower anchor. Mark the unit four-cell
at each such anchor with its corresponding face. These marks
are all in a single reflected pattern of [box.md §1](box.md),
because translations by two preserve the pattern. That proof
bounds the expectation of **any subset** of $m$ such exponential
marks $\exp(\beta V/8)$ by $C_0^m$, by the normalized maximum
argument there. Markov's inequality bounds the joint exception
probability by $(C e^{-c\beta h})^k$ after absorbing the list count.
Each sensor of $J$ must be exceptional or have a successful coin.
Expand over these choices and use independence of the coins to
obtain (1). No spatial independence of the Wilson links was used.

For $w=\beta\sigma\to\infty$ take, for example,
$h=\min(1/2,\sqrt w/\beta)$ and $\eta=1/\sqrt w$. Then
$q_*=p+C e^{-c\beta h}\to0$. A connected set of size $m$ at a
specified root can be encoded by a walk of length $2(m-1)$
traversing its spanning tree. Hence the probability of a component
of size at least $m$ anywhere is at most $C N^3(C' q_*)^m$.
At fixed $\sigma$ and $\beta\asymp\log N$ this gives size
$O(\log N/\log\log N)$ with high probability. At fixed noise
one can instead keep $h,\eta$ small positive constants, so that
$C'q_*<1/2$ eventually and the Fisher bound is constant.
The estimates transfer to bounded tilts with the corresponding
density factor. The geometric conclusions concern **sensor**
components. The unsampled lattice between them still interacts.

## 3. A specific sufficient estimate for physical witnesses

Let $B$ be any real centered bounded witness, rescaled to
$|B|\le1$. Compare the field laws with densities $1+B$ and $1-B$
relative to the original law. If $Y$ denotes **all** noisy data,
then
$$
          \operatorname{TV}(P^+_Y,P^-_Y)=E|E[B\mid Y]| .       \tag{2}
$$
This follows by projecting the two densities onto $Y$. Since the
conditional mean is bounded by one, vanishing here is equivalent
to vanishing of its squared norm. Conversely a nonzero left side
detects some information about this witness.

Let $\pi_\pm$ be the label laws under the tilts. At matching labels
$A$ couple the two conditional laws of the clean trace vector
on $S(A)$ in any way. Write $D_A$ for the infimum expected sum
of squared coordinate differences over these couplings. Then
$$
 E|E[B\mid Y]|\le
 \operatorname{TV}(\pi_+,\pi_-)+
 \left[\frac{\sum_A \min(\pi_+(A),\pi_-(A))D_A}
 {4p\eta\sigma^2}\right]^{1/2}.                              \tag{3}
$$
Ignore zero common mass. Couple the labels maximally. At identical
labels use §1, convexity of TV under mixing and Cauchy–Schwarz.
The infimum permits a **different coupling for each actual mask**.
The cost uses the joint conditional law across *all* components.

At fixed noise with small constant $h,\eta$, it would suffice to
show that the labels have vanishing distinguishability and that
the weighted transport cost is $o(1)$. An rms change of order
$N^{-2}$ per requested trace would more than suffice, because
there are only $O(N^3)$ possible traces. The borderline rms
scale is $N^{-3/2}$ for a positive density of requests. These are
sufficient conditions. Failure of this bound does not show that
the noisy signal survives. In particular the extra labels may
make the comparison strictly harder.

For the physical experiment take the concatenated cuts of
[noise-loops.md §5](noise-loops.md), conditioning on the chosen
remote cut position. Apply the criterion to each fixed bounded
witness after centering and rescaling. Average the RHS over cut
positions. If it vanishes in the physical limits, the prediction
gain of the filtered word vanishes under the bounded approximation
hypotheses, by the same screening and projection argument there.
This tests visibility at one noise level. A gap would still require
a common positive physical decay rate.

## 4. Where changing frames after the draw succeeds

**Comparison theorem.** On a spatial three-torus of side $N$, let
$D_l$ be deterministic SU(2) links with every elementary plaquette
at bi-invariant distance $\le K/N^2$ from identity. Compare any two
such backgrounds, allowing different winding. Set $U_l=X_l D_l$
on the positive links. The $X_l$ are independent with conjugation
invariant laws common to both experiments, with
$\max_l\Pr(d(X_l,1)>u)\to0$ for each fixed $u>0$.
At fixed $\sigma>0$ the TV distance of the two entire noisy arrays
is $O_{K,\sigma}(N^{-1/2})$. For flat backgrounds it is at most
$Ce^{-cN}$. This is a model of independent microscopic errors,
**not** the Wilson measure.

**Choose a common set before coupling the errors.** Fix small
constant $h,\eta$ so $p$ in §1 is sufficiently small. Reveal
the flags $d(X_l,1)>u$ for small fixed $u$. Treat as exceptional
every sensor touching any flagged link, regardless of its value.
For the other sensors the clean group product is within
$6u+2K/N^2$ of identity by telescoping, so $1-Q\le h$ for
small enough $u$ and large $N$. Use §1 with the same coins.
This enlarged label law agrees exactly across backgrounds. The
component tail follows as in §2, using independence and bounded
incidence of the link flags in place of the chessboard estimate.
In particular rooted component sizes have bounded moments of
all fixed orders.

**Now choose frames.** For a component of $m$ requested loops,
its union graph has at most $6m$ edges. When $m<N/20$, all its
cycles lift closed to the universal cover. Choose a spanning tree
and gauge each background to identity on it. Each remaining edge
is a based loop of length at most $6m+1$. A closed lifted walk
of length $l$ fills with at most $Cl^2$ squares by commuting
coordinate steps until opposite steps cancel. Replacing consecutive
steps by the other two around a square costs at most $K/N^2$ by
bi-invariance. Thus the transformed background links differ by
at most $C K m^2/N^2$.

Different components have disjoint vertices. Extend the chosen
gauges to all other vertices arbitrarily. In either transformed
field the link errors are conjugated at the initial vertex.
Conditional on the flags and coins they are still independent
and isotropic. Couple them **identically in these new frames**.
Undoing the gauges preserves every trace and restores both correct
conditional laws. The squared cost of this component is at most
$C K^2 m^5/N^4$. Summing by roots and using the fourth moment
of rooted sizes costs $O(K^2/N)$ on the small-component event.
Section 1 then proves the TV bound. Large components cost at
most their probability $O(e^{-cN})$. For flat backgrounds the
small-component cost is exactly zero. No single fixed framing
needs to work for all possible requested sets.

### Failure of a natural common-noise choice

Take $D=1$ versus constant first-direction links
$A=\exp(i\theta/N)$, other links identity. The latter is flat
with a winding transport $\exp(i\theta)$. Let
$X=\cos e+\sin e\,u$ with $u$ uniform on the imaginary unit
sphere, $e=1/\sqrt{\log N}$. Copy the same link errors in the
original coordinates. For one affected square the two traces
have the form $s(UV)$ and $s(UAVA^{-1})$, by cyclic reordering,
where $U,V$ are independent products of two independent errors
or their inverses. Both imaginary parts have covariance $t I$,
$$
           t=(1-\cos^4 e-\sin^4 e/3)/3 .
$$
Indeed the scalar of the product has second moment
$\cos^4 e+\sin^4 e/3$ by isotropy. The mean squared discrepancy
is $t^2\|I-\operatorname{Ad} A\|_F^2=8t^2\sin^2(\theta/N)$.
There are $2N^3$ affected squares. Even before including six-link
traces, this particular transport cost grows as
$N/(\log N)^2$ for fixed nonzero $\theta$. Yet the full noisy
laws above are exponentially close. This is a failure of the
specified coupling, with no lower bound on optimal cost.

## 5. A wall even with perfectly independent flags

Here is a competing law on actual SU(2) spatial links. It is
designed to keep a bit through **correlations between distant
components**. It has no Wilson dynamics.

Take $N$ divisible by four. Put one positive first-direction
link at each vertex of $4\mathbb Z^3$ modulo $N$ and set all
other links to identity. Write $n=N/4$. Take $k\ge2$ and
$m_1=\lfloor n/k\rfloor$. In each row group positions
$j,j+m_1,\ldots,j+(k-1)m_1$ in coarse units for $0\le j<m_1$.
Ignore leftovers by setting their links to identity. There are
$M=n^2 m_1$ groups. Let $B$ be a fair sign. In each group choose
$k$ fair signs $u_l$ uniformly subject to $\prod_l u_l=B$,
independently between groups given $B$. Use link scalar
$1-d(1+u_l)$ and any consistent choice of unit quaternion with
that scalar, $d=(\log N)^{-2}$. Independent vertex gauge rotations
can be included.

Every short trace uses at most one such link by the spacing,
so all are ordinary for large $N$. The mask is independent of
$B$. Every collection reading fewer than $k$ distinct selected
links is independent of $B$, as is every single region of
diameter less than $4m_1-O(1)$. Every polynomial in noisy
traces of total degree below $k$ has zero covariance with $B$.
The mask component tail implies that with high probability no
individual component spans even two links in the same group
for the choice of $k$ below. Its own data give no information
about $B$.

Nevertheless choose one distinct square per selected link.
Multiply $(1-d-Y_l)/d$ across each group and average the products.
Given $B$ the mean is $B$ and variance is
$$
                ((1+\sigma^2/d^2)^k-1)/M .
$$
For $k=\lfloor c\log N/\log\log N\rfloor$ with $0<c<3/4$,
the numerator is $N^{4c+o(1)}$ while $M=N^{3+o(1)}$.
The sign therefore recovers $B$ with vanishing error at every
fixed noise level. The group relation is very nonlocal. This law
shows precisely why (1), flat local marginals and all fixed-degree
tests would be insufficient on their own.

**Next test.** [The adaptive comparison](adaptive.md) covers a separated subclass.
For the genuine Wilson law expose the requested
components in a fixed order. At each component compare its two
conditional marginal laws *given the actual earlier readings*.
A sum of expected conditional KL divergences tending to zero,
including the label divergence, would finish the noisy invisibility
test by the chain rule and Pinsker. The example above warns that
the last member of a distant group can be very different after
such conditioning. Controlling that response, even averaged over
the order, would use the dynamics missing in this example.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_sparse.py`.
It checks the Gaussian split by quadrature, the flat-twist cost
on independent squares, and lifts of the actual length-four and
length-six supports on a small periodic lattice. The finite
masks are illustrative independent draws. They do not simulate
the Wilson law. The last check tests the dispersed bit calculation.
