# Can earlier answers unlock a distant reading?

[Proof map](proof-map.md) · [Scattered readings](sparse.md) · [Checks](check_adaptive.py)

**Idea.** Give the observer a more aggressive option. It can choose
where to look next from everything it has already seen. Compare
this with a game in which every answer comes from a fresh lattice.
A useful way to do the accounting is to keep *all possible future
products* in the calculation. For each product, the change of its
unnormalized prediction has mean zero under the fresh-answer game.
This avoids dividing by the probability of a rare history.

* 🟢 For the Wilson law alone, a single fixed patch behind an empty
  buffer has small **average** information gain after arbitrary
  exterior observations. This works for short buffers and a
  limited number of patches. **Changing the order of replacement**
  also gives an adaptive guarantee without charging the number of
  available locations (§1).
* 🟡 Given a specified one-stencil replication estimate, even an
  adaptive observer with a polynomially growing number of queries
  cannot distinguish the two games at the spacings below. The
  estimate must hold on one common cutoff sequence. This is an
  extra hypothesis. It has not been verified here.
* 🔴 The groups of [sparse.md](sparse.md) can be much closer than
  these spacings. They are also selected using the underlying
  field. Neither their joint observation law nor the mass gap
  is settled by these results.

## 1. A history the Wilson law can handle directly

Use [patch.md (1)](patch.md) with $n=\lfloor\beta^{1/64}\rfloor$.
Fix a cube $A$ of side $k\le n/2$ in lattice steps, and let $D$
be the raw field beyond its $2n$ buffer. Let $T$ be **any**
history generated from $D$ and independent randomness, including
earlier measurements, and let $B$ be any exterior variable. Take
a fresh measurement $Y$ of $U_A$ independent of everything else
given $U_A$. Then
$$
 I(B;Y\mid T)\le I(B,T;Y)\le I(D;U_A)
                \le C k^4\log\beta/n .                         \tag{1}
$$
This uses the chain rule and data processing. It makes no assertion
for each value of $T$. Even the exact raw patch is allowed. For
a fixed menu of $m$ pairwise buffered patches and an exterior
target, revealing *all* patches costs at most $m$ times the bound
by the chain rule. Choosing from that menu in any order cannot
cost more. This proof charges the entire menu, and the numerical
powers of $\beta$ are far too small for a physical slice.

### Replace the first answer first

The menu penalty can be eliminated if the observer starts without
field information. Let $d$ be the maximum **number actually read**.
For every transcript require every later patch and the external
target to lie in the far set of each earlier patch. Use one fixed
target or an entire fixed exterior field that is far from every
allowed patch. Choose locations, stopping times and measurement
rules from the answers and independent randomness. Compare the
joint target and transcript with the same policy run on a fresh
independent lattice per answer, independent of the target.

For query $i$ let $A_i$ denote its input patch and $D_i$ its
whole far field. For these two games the TV distance is at most
$$
 d\sup_i \operatorname{TV}(P_{A_i,D_i},P_{A_i}\otimes P_{D_i})
 \le C d k^2\sqrt{\log\beta/n}.                               \tag{1a}
$$
Indeed compare games with the first $j$ and first $j+1$ answers
fresh, respectively. After the fresh prefix, one common lattice
supplies all remaining answers and the target. Condition on that
prefix and the seed. The first real query in the former game is
now fixed **independently of the common lattice**. In both games
the entire future, including its subsequent adaptive choices,
is one and the same probability kernel of this query's patch
and its far field. The only difference is their joint versus
product law. Data processing, summation over switches, and
Pinsker with patch.md give (1a). Stop steps cost zero. No union
bound over possible locations occurs.

For example with fixed $k$, even exact readings chosen among an
arbitrarily large menu at these spacings lose the target if
$d=o(\beta^{1/128}/\sqrt{\log\beta})$. The power is tiny. This
is a genuine improvement when the number of choices is much
larger than $d$. For a predetermined menu one should use the
better square-root dependence on its size from (1). In particular
(1a) is not a uniform bound conditional on every past. With an
initial address supplied by the field a selector could simply
pick a rare informative site. Replacing the *last* answer first
would encounter the very same selection problem.

## 2. A conditional test with a much larger menu

Use the isotropic SU(2) Wilson lattice at fixed physical period,
with $N$ sites per axis, $\beta\asymp\log N$. Use site-reflection
seams at two antipodal times. Write $S$ for their full link data.
The observer queries one or two spatial slices in the interior
of one time half, with a fixed positive physical clearance from
the seams and, for two, from one another. Any exterior target
in the opposite half is allowed. Each query is a fixed finite
patch translated to a chosen anchor, from a fixed finite list.
Allow the following two experiments separately.

1. A bounded fixed number of local four- and six-link traces plus
   independent Gaussian errors of fixed positive standard deviation.
2. All raw links of the patch exactly.

The observer may use past answers and its own independent seed
to choose the next anchor and type or stop. Its initial choices
cannot use the field. There are $D=O(N^3)$ possible actions.
In every transcript, distinct queries must be at least
$10r$ apart in periodic sup distance, for
$r=N^{b+o(1)}$, $0<b<1$. No repeated sites. Padding with stop
actions is permitted. The **reference** runs exactly the same
policy, answering each time from the true single-query marginal,
independent of previous answers given the action.

### Local hypothesis

Assume an admitted tiling into four-cubes of side $r$ with
even cell counts and site seams. For every fixed real smooth
gauge-invariant function $F$ of a fixed stencil (including a
one-plaquette halo around the queried links), assume
$$
 z_r(F-EF)\le N^{-p b+o(1)},                                    \tag{2}
$$
uniformly over translated interior placements with any fixed
positive relative margin, including the finite orientation images.
Here $z_r$ is the replication seminorm of [nested.md](nested.md)
and $p>0$. The little-oh may depend on the fixed function and
margin. The sequence must work simultaneously for the smooth
functions. We use $p=3$ as a candidate based on the conditional
source discussion in [scalar.md §1](scalar.md). A bound only
on one plaquette or each fixed polynomial with uncontrolled
degree dependence does **not** imply this smooth hypothesis.
The interior site-seam version is motivated by the bracketing
in the proof of Lemma 23.2 of the
[November manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf).
That lemma at a fixed physical cell side alone does not give (2).

### Conclusion

For every $s<p b$ with $s>0$, the joint TV distance between
the actual exterior and transcript, and the same exterior with
an independent reference transcript, tends to zero if
$$
 \begin{array}{ll}
        \sqrt m\,N^{-s}\to0 &\text{for noisy traces},\\
        m\,N^{-s}\to0 &\text{for exact raw links}.
 \end{array}                                                   \tag{3}
$$
Here $m$ bounds the number of queries, and the conclusion is
uniform over all such policies. The seed can be included.
Packing permits $m=O((N/r)^3)$, so for $p=3$ the **entire
packing range** is covered when $b>1/3$ for noisy traces and
$b>1/2$ for raw data. For example at $b=2/5$, order $N^{9/5}$
noisy queries are allowed. The physical spacing still tends to
zero. No restriction is placed on the decoder of the transcript.

The result controls arbitrary bounded predictions of a bounded
exterior variable. For centered $|B|\le1$, the expected absolute
posterior mean is at most twice the TV distance, by testing
against the sign of that mean. Its squared norm is no larger.
In particular a final answer cannot unlock an order-one exterior
signal on histories of nonvanishing total probability. In the
fixed-pin application choose the seams to keep the bounded
witness outside and both queried cuts inside, for fixed $t>0$.
For example use a seam strictly between 0 and $t$ and its
antipode with $p_{\rm pin}\le L$ as in [relative.md §4](relative.md).
The two cut locations can be publicly fixed before sampling.
The conclusion does not give the observer the complete pin as
a field-dependent selector.

## 3. From one stencil to arbitrarily many factors

Here are two technical points needed before applying reflection.

**Uniformity for smooth tests.** For any $q<p b$ and fixed
margin, the seminorms $N^q z_r(F-EF)$ are pointwise bounded
on the Fréchet space of real smooth invariant functions of the
stencil. They are continuous for fixed lattice and placement
since $z_r\le\|\cdot\|_\infty$. By Baire they are bounded
simultaneously by $C\|F\|_{C^d}$ for some finite $d$. Indeed
the closed sets where their supremum is bounded by an integer
cover the space. Subtract two points in an interior neighborhood
of one such set and rescale. This is why a common sequence in
(2) matters. We can increase $d$ by any fixed amount.

**Cells crossed by the stencil.** For $k$ separated stencils
inside the half let $F_i$ be any centered invariant smooth
factors there. Then for each $s_0<p b$, increasing $d$ if
necessary,
$$
 \left\| E\left[\prod_{i=1}^k F_i\mid S\right]\right\|_2
          \le (C N^{-s_0})^k\prod_i\|F_i\|_{C^d}.             \tag{4}
$$
Square the norm by site reflection and conditional independence
in the two halves. There are now $2k$ stencils with mutual
separations at least $10r$ for large $N$. Pick $s_0<q<p b$.
A uniform shift of the four-dimensional cell grid leaves at
most a fraction $\delta$ of them outside a fixed small relative
interior margin for at least one shift. This follows by averaging
the *number* of misses over shifts, using a margin small compared
to $\delta$. Choose $(1-\delta)q>s_0$.

A missed stencil might actually straddle a seam. Expand it
absolutely into products of bounded one-link functions, assigning
each link to an incident cell containing it. The absolute
coefficient sum with supremum norms included is at most
$C\|F_i\|_{C^d}$. To see this, extend from a fixed product of
unit quaternion spheres to a periodic Euclidean box by radial
projection with a smooth cutoff away from zero in each block.
Fourier coefficients are absolutely summable by integrating
by parts more times than the total dimension. Split complex
exponentials into real products, at fixed cost. The assigned
cells of distinct stencils are disjoint. Site reflection
positivity applies also to non-invariant bounded factors and
to links in a shared face assigned to one cell. Conditional on
the seam links the two halves are reflected independent laws,
and the on-seam factors are fixed. The usual replicated product
inequality follows by reflection Cauchy–Schwarz and maximizing
over cell assignments as in (23.10) of the manuscript. Thus
interior stencils receive the seminorm bound and every missed
one just its expansion cost, including all terms of its series.
Taking the square root gives (4). This argument avoids assuming
a grid shift fitting *every* point of a large set.

### Exact patch densities

Let $x$ be a possible raw patch answer, with product probability
Haar reference $dx$. Conditional on all other links its Wilson
density $K_i(x;U)$ depends on just the neighboring links.
For a fixed number $l$ of queried links it is bounded by
$(C\beta)^{3l}$ by the ball argument of [patch.md §2](patch.md).
Its derivatives of each fixed order $d$ in the neighboring links
cost at most another $C_d(1+\beta)^d$, uniformly in $x$.
Indeed differentiate numerator and normalization. Derivatives
of the unnormalized factor divided by that factor are so
bounded since only finitely many plaquettes touch the patch.
Integrating gives the same bound relative to the normalization,
and differentiation of its reciprocal gives the assertion.

For a fixed separated list these conditional densities multiply
given the complement since no plaquette touches two patches.
The density given $S$ is their product averaged conditional on
$S$. In each factor average the neighboring field over gauge
changes at every vertex of its support, keeping $x$ fixed as
a parameter. This leaves the product expectation unchanged
by invariance of the complementary marginal conditional on $S$.
The vertex sets are disjoint and miss the seams. The resulting
functions $\bar K_i(x;U)$ are invariant smooth local functions
of the neighboring links, with the same derivative bounds by
isometry. Their mean $f_i(x)$ is the single-answer density.
Consequently for every subset $J$ of query positions and every
answer list,
$$
 \left\|E\left[\prod_{i\in J}(\bar K_i(x_i;U)-f_i(x_i))
             \mid S\right]\right\|_2\le N^{-s_1|J|}           \tag{5}
$$
for any $s_1<p b$ eventually. Apply (4) with slack for powers
of $\log N$. This is a statement about densities relative to
Haar, with no division by their possible small values.

Freeze the seed and a transcript. Its actions are now fixed,
so its density is the corresponding joint density evaluated
on that path. Expand each factor as $f_i+(\bar K_i-f_i)$.
Subtracting the reference removes the empty subset. For a
fixed subset of $j$ marked **steps**, (5) bounds the seam
$L^1$ cost by $N^{-s_1 j}$ times the product of the other
marginal densities. Integrate answers in reverse chronological
order. At unmarked steps the marginal integrates to one
conditional on the history. At marked steps the reference Haar
volume is one. A stop contributes only an unmarked dummy point.
Summing gives at most $(1+N^{-s_1})^m-1$ in $L^1$. This proves
the exact-data line of (3).

## 4. Why measurement noise allows more questions

For noisy action $i$ write $f_i(y\mid U)$ for the Gaussian
density at the local trace vector, $f_i(y)=E f_i(y\mid U)$,
and $L_i(y,U)=f_i(y\mid U)/f_i(y)$. Under the reference game
the next answer has density $f_i$ given the past and action.
Work in the real Hilbert space $\mathcal H=L^2(S)$ of the
unconditional seam law. The centered response of one query is
$L_i(y,\cdot)-1$. Alternatively it can be decomposed by the
raw patch densities above.

We use the latter option. For a separated list $J$ of future
actions and fixed raw answers $x_J$, keep the following
$\mathcal H$-valued quantity after $t$ reference steps:
$$
 M_{J,t}(x_J)=E\left[
   \prod_{j\in J}(\bar K_j(x_j;U)-f^{\rm raw}_j(x_j))
   \prod_{l\le t} L_{i_l}(y_l,U)\mid S\right].                \tag{6}
$$
Stop this process **before** the first action conflicting with
$J$ (distance below $10r$), based only on the past. A stopped
policy has zero further increments. The process starts with
norm bounded by (5). For an allowed next action $i$,
$$
 M_{J,t+1}-M_{J,t}
    =\int M_{J\cup\{i\},t}(x_J,x)\,
            \frac{f_i(y\mid x)}{f_i(y)}\,dx .                 \tag{7}
$$
Here $f_i(y\mid x)$ uses the traces of the raw answer $x$.
To verify (7), integrate out the new patch with its Wilson
conditional density and gauge average the neighboring links.
All other factors are invariant and supported away from that
patch and its halo. Subtracting the raw marginal gives exactly
the minus-one term. The larger list has not been stopped by
any earlier action on this branch. Integrating over the new
reference answer gives zero, since $\int M_{J\cup\{i\},t}\,dx=0$.
In particular (6) is a martingale. For $J=\varnothing$ it
starts at one and ends at the conditional transcript likelihood
ratio relative to the reference.

For $h\ge2$,
$$
 \sup_i\left\|\sup_x f_i(y\mid x)/f_i(y)\right\|_{L^h(f_i)}
       \le e^{C_\sigma h} .
$$
Indeed all mean vectors are uniformly bounded in fixed
dimension. The ratio is at most $\exp(C_\sigma(1+|y|))$ by
comparing any two Gaussian shifts. The reference is a mixture
of those shifts.

Let $A_{k,t}$ be the supremum over separated lists of size $k$
and deterministic $x_J$ of the $L^h(\text{reference};\mathcal H)$
norm of $M_{J,t}$, zero for an empty class. At the next step
Minkowski, conditioning on the past and bounding the maximum over
$D$ possible actions in $L^h$ give
$$
 \|M_{J,t+1}-M_{J,t}\|_{L^h(\mathcal H)}
       \le e^{C_\sigma h}D^{1/h} A_{k+1,t}.
$$
There is no supremum over the continuum of answers inside the
expectation for $M$. Integrate the new $x$ with probability
Haar first in the Minkowski bound for each possible action,
then sum the $h$-th powers over actions.

For a Hilbert-valued martingale step $X\mapsto X+Z$,
$\|X+Z\|_h^2\le\|X\|_h^2+(h-1)\|Z\|_h^2$.
Indeed the first derivative of $\|X+uZ\|_h^2$ vanishes at
zero by conditional centering. Its second derivative is bounded
by $2(h-1)\|Z\|_h^2$ by differentiating, dropping the nonpositive
outer second derivative of the power $2/h$, and applying Hölder.
Add a constant orthogonal coordinate and take it to zero for
regularization. Thus, putting $C_h=(h-1)e^{2C_\sigma h}D^{2/h}$,
$$
 A_{k,t+1}^2\le A_{k,t}^2+C_h A_{k+1,t}^2,\qquad
 A_{0,m}^2\le (1+C_h N^{-2s_1})^m .
$$
Take $h=\max(2,\sqrt{\log N})$ so $C_h=N^{o(1)}$.
Choose $s<s_1<p b$. The actual joint chi-square divergence
of seam and transcript relative to the independent reference is
$E_{\rm ref}\|M_{\varnothing,m}\|_{\mathcal H}^2-1$.
It is at most $\exp(m C_h N^{-2s_1})-1$, which tends to zero
in (3). The opposite exterior can be generated from the seam
by the same conditional law in both games. This finishes the
proof, including randomized policies by averaging over the seed.

**A simpler version with a weaker source assumption.** For
noisy data alone, one can use future *noisy* centered factors
$(L_j(y_j,U)-1)/w_j(y_j)$ in (6), where $w_j$ bounds their
$C^d$ norms by $e^{C(1+|y_j|)}$. The increment is then the
new process at the fresh $y$ times $w_i(y)$, with no integral.
Conditioning on the selected action and integrating $y$ gives
the same bound. In this version it suffices to assume the
uniform seminorm bound directly for these smooth likelihoods
with that envelope. The assertion does not follow just from
small ordinary two-point functions.

## 5. Does this actually rule out the dispersed sign?

Thin the construction in [sparse.md §5](sparse.md) to one selected
link per box of side $\lceil 20r\rceil$, keeping a margin at the
periodic seam. Write $n=\lfloor N/\lceil20r\rceil\rfloor$.
Group signs as there, with
$k=\lfloor c\log N/\log\log N\rfloor$ and
$0<c<3(1-b)/4$. There are $M=N^{3(1-b)+o(1)}$ groups.
Even one noisy square per selected link, a nonadaptive allowed
packing, recovers the bit. The product estimator has variance
$N^{4c-3(1-b)+o(1)}$ about that bit. Yet every subset of
fewer than $k$ readings is individually blind. In the reference
game the bit is independent of the answers. These laws therefore
cannot have the conclusion of (3), including for $1/3<b<1$.
If comparing only transcripts, without an exterior bit, split
the groups in half. Their two estimated signs agree with
probability tending to one in the planted experiment and exactly
one half in the fresh-answer experiment by symmetry.

This identifies the missing condition in that example. It
cannot obey the full hierarchy of product bounds (4) at these
spacings. Even the product of the centered clean scalars in
**two** distinct complete groups has expectation $d^{2k}$,
$d=(\log N)^{-2}$, compared with the putative upper bound
$(C N^{-s_0})^{2k}$ for any $s_0>0$. This test needs neither
the physical word nor noisy likelihoods. It uses the growing
order of the product.

**Where the argument stops.** The permitted spacing shrinks
in physical units, yet grows as a power of the lattice size.
The sparse representation has many requests at much shorter
distances. One may not partition those requests into separated
colors, apply (3) to each color marginal and add the results.
The other colors share the same field. The open estimate
is to keep the centered response small with *nearby* readings
already present, or to treat a growing neighborhood as one
query with controlled cost. The result here also does not
address the information in the exceptional labels of sparse.md.

[Block update](blocks.md) addresses touching neighborhoods at short scales and gives a dense-slice comparison test.

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_adaptive.py`
for a finite check of the recursion, a selection bias example,
and the dispersed-sign obstruction. These are algebraic controls.
They do not establish (2) or a physical decay rate.
