# One fixed pin detects the spectral edge

[Proof map](proof-map.md) · [Two moving cuts](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm) · [Checks](check_fixed_pin.py)

**Result.** Under the reconstruction and approximation assumptions
below, the squared prediction of a time difference, propagated
away from the word with the remote slice held fixed, has lower
exponential decay rate **twice the bottom energy seen by the word**.
This gives a route with no estimate on the fraction recovered at a
moving far cut. It changes the trajectory where the near estimate
is needed. The positive uniform rate in four dimensions is open.

The useful trick is asymmetric. Propagate the original cutoff word,
whose ordinary second moment may diverge. Use a bounded approximation
only as a witness on the other side. Its bound may be arbitrarily
bad as the approximation improves. Remove that cost by locating
spectral support **before** taking the approximation limit.

## 1. Setup and hypotheses

Take a periodic Wilson lattice of time circumference $2L$, temporal
mesh $a$, and complete spatial orbit data $X_s$ on slice $s$. Use
the separator and reflection identities of [bridge.md §4](bridge.md#4-periodic-first-then-infinite-volume).
First take the cutoff limit at fixed physical period, then a chosen
infinite-volume subsequence. Write $\overline{\lim}$ for these two
successive upper limits. The physical times below stay fixed through
both limits. Choose grid-aligned seams and translations.

Let $U$ be a real separated word in a fixed negative time slab
$[-d,-c]$, $c>0$, with vector $u$ in the reflected Hilbert space. Take the field
labels real under ordinary conjugation, including the required
reflected labels. Complex spans may be taken after this choice.
Write $\tau_s$ for translation of the support by $s$ and $\theta$
for reflected conjugation in time zero. Use
$$
 F=U-\tau_{-\delta}U,\qquad v=(I-e^{-\delta H})u,\qquad \delta>0 .
$$
Use the same letters for cutoff representatives. The filter removes
the entire zero-energy space and preserves every positive spectral
edge. Let $m_v$ be the infimum of the support of the energy measure
of $v$, assumed nonzero. It can be zero.

We use the following inputs, conditional for the proposed construction.

1. The separated reflected correlations of $F$ converge for fixed
   translations to $C(s)=\langle v,e^{-sH}v\rangle$. In particular
   $C(s)\to0$ as $s\to\infty$, even without a gap. The projected
   word family must span densely in the positive sector for a claim
   about the whole theory.
2. For each sufficiently large fixed $k$, there are Wilson cylinders
   $B_k$ in the negative half with a common positive collar and
   $\|B_k\|_\infty\le M_k<\infty$ uniformly on cutoff and period
   tails. The only approximation required is
   $$
     \epsilon_k^2=\overline{\lim}\ E[(F-B_k)\theta(F-B_k)]
          \longrightarrow0.                                      \tag{1}
   $$
   No rate or joint large-time estimate is required. For a fixed
   word choose a physical stride $b$ equal to an even multiple of
   the allowed grid spacing, so reflections about half strides are
   available. The stride can depend on the word.

**Source check.** The relevant claim in the [November manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf)
is the *proof* of Lemma 33.1, printed pp. 336–340, especially p. 340,
together with (23.10) and Lemma 23.2. The displayed (33.1) alone
compares two translated copies and does not state (1). The proof
reports a small replication seminorm $z_h(B_k(O)-O^N)$ for each
field on a fixed grid, bounded $z_h$ for both versions, reflection
covariance and shrinking support. To deduce (1), choose a fine
admitted grid for distinct positions in each monomial, its shifts
and reflection. Apply the same approximation to the translated
term. Telescope each product difference and expand its reflected
norm. Each nonzero term has a difference in each half, and the
other factors have bounded seminorms. The occupied centered cells
are distinct in each such term. The chessboard product inequality
therefore gives (1) on that grid. Take a dense collection of
admissible grids, labels and positions using the separated
continuity and density hypotheses of §§36 and 46. This application
is conditional on those external results and the indicated lattice
to physical identification. It does not certify the manuscript.

## 2. A trajectory that never moves the pin

Fix $P=X_{-L}$. Move just the other separator from $0$ to $t$.
For $0\le t<L-d-\delta$ set
$$
 g_t=E[F\mid P,X_t],\qquad p=E[F\mid P],\qquad
 W_a(t)=E|g_t-p|^2,\qquad W(t)=\overline{\lim}\ W_a(t).
$$
The subscript $a$ suppresses the period. For $0\le s<t$ the
separator property gives $g_t=E[g_s\mid P,X_t]$. Thus
$$
 W_a(s)-W_a(t)=E|g_s-g_t|^2.                                    \tag{2}
$$
Every loss is nonnegative. The $X_t$ alone need not form a
stationary chain under the pin.

**Upper bound.** The antipodes $X_t,X_{t-L}$ separate $F$ from
the old pin for fixed $t>0$ at large period. Projecting onto
$P,X_t$ can only decrease the squared norm of that predictor.
Reflection across the antipodes identifies the larger norm.
Likewise the pair $X_D,X_{D-L}$ alone screens $P$ for any fixed
$D>0$ at sufficiently large period. Consequently
$$
 W(t)\le C(2t),\qquad \overline{\lim}\ E|p|^2\le C(2D)\to0 .
                                                                    \tag{3}
$$
At $t=0$ the two cuts start antipodal, giving $W(0)=C(0)$.
These statements give finite bounds without any control on
$E|F|^2$. The pin disappears by first taking the two physical
limits and only then sending $D$ to infinity.

**Opposite test.** Put $\tau_t\theta B_k$ strictly to the right of
$X_t$, before the pin. Conditioning on the two separators gives
$$
 |E[F\,\tau_t\theta B_k]|
 \le M_k\big(\sqrt{W_a(t)}+\|p\|_2\big).                         \tag{4}
$$
The gap between the word and this witness has grown by $t$,
whereas the antipodal correlation in (3) has moved by $2t$.
That factor of two is important.

## 3. Exact rate, including signed cross correlations

**Theorem.** On the specified time grid,
$$
 \boxed{\displaystyle
 \limsup_{n\to\infty} W(nb)^{1/(2n)}=e^{-b m_v}.}                 \tag{5}
$$
Equivalently the liminf of $-\log[W(nb)/W(0)]/(2nb)$ is $m_v$,
with infinite loss allowed. This is an exponential-rate assertion.
It does not assert equality of finite-time norms.

**Proof.** Let $r$ denote the left side. Equation (3) gives
$r\le e^{-bm_v}$. For the converse it is essential that the
mixed readings in (4) can have either sign.

Take simultaneous subsequential limits of all reflected Gram
entries between $F,B_k$ and their translates away from the plane
by integer multiples of $b$, for countably many $k$. Take a
diagonal subsequence at each of the two limit stages. The norms
are bounded on the required tails by (3) for the antipodal raw
correlations and by $M_k$ for the witnesses. Cross entries are
bounded by reflection Cauchy–Schwarz. Full convergence of the
mixed readings is unnecessary. The upper limits in (1), (3) and
(4) bound every such extraction.

In this enlarged reflection space translation away from the plane
by $b$ induces a positive self-adjoint contraction $T$. Indeed
translation symmetry moves a stride to the other slot and gives
symmetry and descent through the null space. A half-stride shift
of both slots gives positivity. For a fixed finite sum $w$ of
translated words the norms of $T^n w$ are bounded uniformly in
$n$ after the limits, by the triangle inequality, the bounded
witnesses and $C(2nb)\le C(0)$. Iterating
$\|Tw\|^2\le\|w\|\,\|T^2w\|$ gives contraction. This argument
uses only the discrete shifts. Denote the resulting vectors by
$f,b_k$. We have $\|f-b_k\|\le\epsilon_k$ and
$\langle f,T^n f\rangle=C(nb)$.

The mixed spectral measure $\mu_k(S)=\langle f,1_S(T)b_k\rangle$
on $[0,1]$ obeys
$$
  \left|\int x^n\,d\mu_k(x)\right|\le M_k\sqrt{W(nb)} .
$$
Hence its support is in $[0,r]$. For clarity, for a finite signed
or complex measure with moment root limsup at most $r$, the
Cauchy transform $\int(z-x)^{-1}d\mu(x)$ has a Laurent series
at infinity convergent throughout $|z|>r$. It agrees with the
transform in both half planes there by analytic continuation.
The jump across every real interval in $(r,\infty)$ vanishes,
so the measure there is zero, including any atom at 1 if $r<1$.
Equivalently integrate the difference of the two boundary values
against a compactly supported test and use the Poisson kernel.

Now pass $k\to\infty$. For $S=(r,1]$, all the mixed projections
vanish, so $\|1_S(T)f\|^2\le\|f\|\epsilon_k\to0$. The moments
$C(nb)$ uniquely identify the diagonal law on $[0,1]$ as the
pushforward under $E\mapsto e^{-bE}$ of the original energy
measure of $v$. Its upper edge is $e^{-bm_v}$, hence at most $r$.
This proves (5).

**Consequence.** For a total family after filtering, the infimum
of the rates in (5) is the mass edge of the specified theory.
A common strictly positive lower bound is equivalent to a gap
there. Indeed a nonzero projection onto any positive-energy band
below the claimed bound must see a member of the total family. A mixture gives its own spectral statement. Transferring
it to phases needs the decomposition and common dense family
as in [visibility.md §2](visibility.md#2-the-open-comparison).
The existence and Yang–Mills identification obligations remain.

## 4. A single open probabilistic estimate

Whenever $W_a(ja)>0$, form the actual fraction lost
$$
 \ell_j=\frac{E|g_{ja}-g_{(j+1)a}|^2}{W_a(ja)}.
$$
The normalized end variance relative to the starting variance is
exactly $\prod_j(1-\ell_j)$ by
(2). If it vanishes, take the accumulated cost as infinite.
Write $\underline{\lim}$ for the corresponding iterated lower
limits, cutoff first. By $W_a(0)\to C(0)>0$, the exact target is
$$
 \inf_F\ \liminf_{n\to\infty}\frac1{2nb}\,
 \underline{\lim}\sum_{0\le j<nb/a}-\log(1-\ell_j)>0.           \tag{6}
$$
The infimum ranges over the chosen individual filtered words
with nonzero limiting norm. No optimization over inputs at
each step is required.

The [sum observation](observation.md) yields the sufficient
bound $\ell_j\ge e^{-I_j}$ with
$I_j=\int_0^\beta c_{g_{ja}-p}(s)\,ds$ for that step. It suffices
that the sum of these lower bounds has a positive common rate
per unit physical time. For example, $I_j\le\log(1/a)+K$ on
a fraction $\alpha>0$ of the steps yields $m\ge\alpha e^{-K}/2$
in the chosen units, with common constants in the limits.
The observation inequality is one-sided, unlike (6).

At each fixed horizon the pin is within that horizon of the
antipode of every traversed step. The good-pin argument of
[scalar.md §5](scalar.md#5-use-in-the-periodic-near-estimate)
and [nested.md](nested.md) therefore still applies under its
SU(2) source assumptions. Restrict to the intersection of good
pin sets before starting propagation. The $O(t/a)$ union costs
only a power at fixed physical time and period, and the discarded
contribution is negligible for the polynomially bounded cutoff
words. Compute the fractions on the restricted law if using
this version. The remaining observation cost is open.

**What changed.** A stride starting exactly at antipodes on
each move, as in [the earlier test](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm),
does not supply (6) automatically. Here the first stride starts
at antipodes and the next starts with the *same* pin. The
path can drift any fixed physical distance from antipodes
before the volume limit. There is no uniform estimate here for
distances comparable to the period. This avoids a separate
far-recovery theorem without proving the old far inequality.

## 5. A falsifiable consequence of a zero gap

The negation of (6) has more structure than a single bad slice.
Take a physical window length $B>0$ and any tolerance
$0<\eta<1$. If the edge is zero, there are arbitrarily long
fixed horizons, filtered words and arbitrarily large periods
with arbitrarily fine cutoffs on which **one and the same word**
gives both of the following effects.

* On some window of length at least $B$, its centered predictors
  $f_j=g_{ja}-p$ satisfy
  $$
     E|f_j-f_{j_0}|^2\le\eta E|f_{j_0}|^2
  $$
  for every step from the start $j_0$ to the end of the window.
* For at least a $1-\sqrt\eta$ fraction of steps in that window,
  the observation at precision $\beta$ predicts the incoming
  $f_j$ with residual fraction at most $\sqrt\eta\,a/B$.
  Equivalently $I_j\ge\log(B/a)+\tfrac12\log(1/\eta)$.

Indeed use (6) with average log loss per unit time smaller
than $\eta/(4B)$, choosing the word before the horizon and the
horizon before the two physical limits. Choose the horizon
at least $4B$. Divide it into full blocks of $\lceil B/a\rceil$
steps, dropping the last incomplete block. For small $a$ there
are at least $t/(4B)$ full blocks. One has total log loss at
most $\eta$, and the sum of its $\ell_j$ is at most $\eta$.
Projection as in (2) bounds the squared change on every prefix
by $(1-e^{-\eta})W_a(j_0 a)$. Markov's inequality on the
step index and $e^{-I_j}\le\ell_j$ give the second assertion.
The same argument can use the restricted good-pin law in §4
if the source estimates apply.

Thus a useful way to attack the problem is to rule out a
predictor that persists across a physical window **and** can be
read to better than order $a$ in relative mean square on nearly
every step. The input at each step is dictated by the preceding ones, so
optimizing a different function at every precision can obscure
this obstruction.
The converse for arbitrary windows is not asserted.

[Averaging over the window](window.md) gives a stronger
measurement test and a restricted gradient inequality.
[Local patch information](patch.md) constrains where such
predictions can be read.

## 6. Finite checks

[check_fixed_pin.py](check_fixed_pin.py) uses the electric
[SU(2) square](controls.md) and $F=S_{-1}-S_{-2}$ for the half
trace $S$. It sums the three-slice innovation independently
of subtracting variances, checks the antipodal bound and a
bounded opposite witness, then compares the rate over 12 steps
with the known infinite-time gap in lattice units.

| Electric coupling | Half period 32 | Half period 128 | Half period 2048 | Exact gap rounded |
|---:|---:|---:|---:|---:|
| 32 | .19047117 | .19045020 | .19045020 | .19045020 |
| 128 | .05556834 | .04705946 | .04705845 | .04705845 |
| 512 | .03749581 | .01383799 | .01173020 | .01173020 |

Quadrature orders 128 and 160 agree within $2\times10^{-10}$
on the reported rates. The short circle can overstate the
limiting gap by more than a factor of three. For a periodic
Gaussian mode with frequency $10^{-4}$ the short half period
32 gives .0328525, whereas a half period of 200000 gives
.0001000. A continuous energy law reaching zero gives only
power decay after time differencing. These are floating-point
controls. They supply no positive lower bound in four dimensions.
