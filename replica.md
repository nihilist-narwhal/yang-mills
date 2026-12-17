# Replica exchange on predictions and a finite cycle test

[Map](proof-map.md) · [Whole-box argument](redraw.md) · [Checks](check_replica.py)

**Follow-up.** The [corner experiment](corner.md) attacks the
uniformity requirement. [A boundary sweep](collar.md) replaces
it with an estimate after local conditional redraws.

**Three levels of the test.** Fix a parent rectangle in
[the two-child experiment](boxes.md#5-an-end-to-end-test-using-only-two-predictions).
Freeze its exterior $e$ and integrate out the middle eighth.
Denote the exclusive ends by $X,Y$ and their joint conditional
law by $J_e$. All dependence on $e$ below is understood.

1. Exchange just the two scalar predictions. This preserves
   the replicated law and charges rejection by the prediction
   differences that matter.
2. Alternate conditional draws between the ends. A finite cycle
   bounds **every** pair of predictions for that exterior.
3. A uniform cycle estimate on a finite list of unpinned
   rectangles would suffice for a physical mass gap under the
   reconstruction and bounded approximation hypotheses. This
   version needs no infinite update-time integral.

The finite identities are proved below. The uniform Wilson
estimate is **open**. It is stronger than the estimate on actual
predictions. The calculations apply to finite positive Wilson
densities and compact gauge groups. The controls in §5 are
simpler models.

## 1. An exact coupling that skips irrelevant variables

Let $p=p(X,e)$ and $q=q(Y,e)$ be real and centered given $e$.
Draw two independent replicas given $e$. Put $a=p_1-p_2$,
$d=q_1-q_2$. Then
$$
 r=\frac{2E[pq]}{E[p^2+q^2]}=\frac{2E[ad]}{E[a^2+d^2]} .
$$
One may average these moments over exteriors, centers and
update times before taking the ratio. Let $P$ denote the law
of the four scalar readings at fixed external parameters.
Let $Q$ be its image by exchanging $q_1,q_2$. Use $P+Q$ as
dominating measure and write $A=\min(1,dQ/dP)$ on the support
of $P$. With probability $A$ exchange the readings, then redraw
the full fields from their conditional laws given the new
readings and $e$. Otherwise hold. The accepted measure
$P\wedge Q$ is exchange invariant, so this is an exact
probability-preserving coupling. Singular conditional laws of
the readings require only disintegration. The redraw may be
computationally difficult.

The signed contribution on accepted pairs vanishes. Thus
$$
            |r|\le \frac{2 E[(1-A)|ad|]}{E[a^2+d^2]} .          \tag{1}
$$
The bound uses a weighted rejection. Ordinary acceptance alone
can miss rare large readings. Starting with the analogous swap
of the **complete** right ends and integrating out the unused
coordinates gives a bound at least as large. Indeed the positive
part of $P-Q$ decreases under pushforward, also when integrated
against a nonnegative function of the retained readings. If
the scalar table is totally positive of order two, i.e. all
ordered two-row, two-column minors are nonnegative, $P-Q$ is
nonnegative on $ad>0$ and nonpositive on $ad<0$. Then (1) is
sharp. There is no such sign assumption for Wilson theory.

## 2. A finite cycle of conditional replicas

Write $\mu,\nu$ for the conditional end marginals and
$k=dJ_e/d(\mu\otimes\nu)$. At finite cutoff $k$ is bounded
by positivity and compactness, with no uniform bound assumed.
The map $Kq(x)=\int k(x,y)q(y)d\nu(y)$ is conditional expectation.
Its singular values are $1,\sigma_1,\sigma_2,\ldots$ with the
first constant mode removed in what follows. For $m\ge1$ define
$$
 Z_m(e)=\int\prod_{i=1}^m k(x_i,y_i)k(x_{i+1},y_i)
               \prod_i d\mu(x_i)d\nu(y_i),\quad x_{m+1}=x_1 .
$$
This positive integral is the trace of $(KK^*)^m$. Consequently
$$
           |r_e|\le\sigma_1\le
        (Z_m(e)-1)^{1/(2m)}=\left(\sum_j\sigma_j^{2m}\right)^{1/(2m)} .
                                                                    \tag{2}
$$
The inequality uses Cauchy and the arithmetic-geometric mean.
The bound decreases to $\sigma_1$. In particular independent
weak channels multiply the $Z_m$ values, while their individual
contributions inside the product are raised to high powers.
Conditional simulation has a direct interpretation. Start on
the left and alternate conditional draws $Y|X$ then $X|Y$.
For even $m$, $Z_m-1$ is the squared $L^2(\mu\otimes\mu)$
distance of the stationary joint density of the initial and
$m/2$-round left states from one. In continuous spaces this is
not the probability of exact return to the starting sample.

The ring uses the **normalized** coupling across the buffer.
If the unnormalized end density after integration of the middle
is $H(x,y)$ relative to reference probabilities, with row and
column integrals $h_L,h_R$ and integral $Z$, then
$k=ZH/(h_Lh_R)$. In the cyclic integral the constants cancel
and a denominator $h_L(x_i)h_R(y_i)$ remains per pair.
Dropping these boundary weights changes the test. For a
nearest-neighbor model, conditional independence allows the
nonzero singular values to be computed using only the facing
boundary layers of the ends. Indeed the operator factors through
the two layers by conditional expectation and isometric inclusion.
Choose layers thick enough that removing them separates the
remaining end interiors from the middle and the other end.

## 3. Sufficient criterion with no pin or update tail

Use the unpinned periodic Wilson field, free links everywhere.
Fix a physical side $B>0$, $b=B/a$, $t=9/16$, $r_*<5/32$ positive
and $k_0$ as in [redraw.md (3)](redraw.md#4-one-finite-list-of-end-predictions).
Write $N=t^{-k_0}$ and $q_*=[(27/32)/(1-r_*)]^4$.

**Open input.** At every one of the $4k_0$ cut shapes between
sides $b$ and $Nb$, for almost every center and exterior assume
$$
                    Z_m(e)-1\le r_*^{2m} .                      \tag{3}
$$
Take some finite $m$, possibly depending on shape. The estimate
must hold on the cutoff and large-volume tails. It is a condition
on physical rectangles with growing numbers of lattice variables.
The essential supremum is demanding. Even rare boundary
conditions can obstruct it. An unweighted average does not
suffice for the following proof.

**Finite-volume consequence.** From (2) and the two-child
iteration, $V_{Nb}(u)\le N^2 q_*^{k_0} G_b(u)$ for every $u$.
Use the localization inequality of [redraw.md §3](redraw.md#3-the-cost-of-localizing-a-whole-box-update)
before any low spectral restriction. With
$\alpha=(2\sqrt2/\pi)^4$, $C_b=(32\pi^2/3)(1+1/b)^6$ it gives
$$
 \|L_bu\|^2\ge
 \frac{\alpha^2(1-1/N)^6/q_*^{k_0}-C_b}{(N-1)^2}\,G_b(u).
$$
The coefficient is bounded below by a fixed $\gamma>0$ for
large $b$. The spectral theorem gives a gap $\gamma$ off the
constants for the whole-box generator. This concerns stochastic
updates. The next step transfers it to Euclidean separation.

**Two separated supports.** Suppose no $b$-box meets both.
Let $f$ be a centered unit function of the first and let $g$
be its projection on the second. Split $L_b=A+B'$ as in
[redraw.md §2](redraw.md#2-two-almost-identical-predictions-force-low-block-spectrum)
so $Af=B'g=0$. With $v=L_b^{-1}f$ on the centered space,
$$
 1=\langle f-g,B'v\rangle\le\|f-g\|\sqrt{1+J_b/\gamma},
 \qquad J_b=16(1+1/b)^4.
$$
Thus the maximal correlation is at most
$\sqrt{J_b/(J_b+\gamma)}\le \xi<1$ uniformly. This holds also
for unions of slices separated from the other support.

**Physical consequence.** For bounded words in fixed-width
opposed slabs, insert successive pairs of separating spatial
slices on the two arcs between the slabs, at a common physical
stride $D>B$ with rounding room. On a long enough circle both
arcs accommodate at least $s/D-O(1)$ pairs at separation $s$,
placing them successively outward from the first slab.
Consecutive pairs are separated by more than $B$ also across
the two arms. Each pair screens the first slab from the remainder
by the spatial Markov property. Successive conditional
expectations therefore contract centered norms by $\xi$ per
step. Covariance decays at rate at least $-\log\xi/D$ in the
cutoff then large-volume limit, with word-dependent prefactors.

For precision, take the bounded negative-slab approximants
$B_j$ to a filtered word $F$ from
[fixed-pin.md §1](fixed-pin.md#1-setup-and-hypotheses), with
support in fixed physical slabs for each $j$. Use a grid of
allowed time translations as there. In a common subsequential
reflection space, center each $B_j$ by its mean. Its translated
reflected moments are the covariances just bounded, so its
positive spectral measure has no support at energies below
$-\log\xi/D$. This follows by taking moment roots on the grid.
The centering does not spoil convergence in reflection norm
since $F$ has zero mean and the vacuum projection is contractive.
Equivalently one can take the limiting reflected Gram matrices
on the time grid as in the fixed-pin proof. Passing $j\to\infty$
after excluding the low spectral band transfers the same bound
to $F$. The filtered family must be total on the positive
sector. These are conditional implications. No new continuum
construction or verification of the external inputs is supplied.

## 4. If uniform control is too strong

For the actual predictors a weaker route is to bound the
weighted rejection (1) in the integrated test of
[redraw.md §6](redraw.md#6-a-two-copy-version-without-spectral-projection).
Alternatively apply (2) at each exterior and average the bound
capped at one with weights $E[p^2+q^2\mid e]$. This preserves
the late-time obligation. An exact further reduction is available
by using only the scalar pair $(p,q)$ to define $K$. For finite
Wilson end densities the likelihood ratio of this pair is a
conditional expectation of the full ratio under product marginals.
It stays bounded, and conditional expectation on the reduced
spaces is a compression of $K$. All Schatten norms of the
nonconstant part can only decrease. This last version depends
on the predictors themselves.

## 5. Stress tests

**Many independent electric squares.** Use the stationary
SU(2) electric square of [controls.md](controls.md), zero
spatial potential, $\beta=24$, eight steps between ends.
The class kernel on Haar class measure has the characters as
eigenfunctions with eigenvalues
$\lambda_j=[I_{j+1}(24)/I_1(24)]^{32}$ for $j\ge0$.
The half trace carries the first nonconstant mode. In 1,024
independent copies, let the actual readings use only this
coordinate on the first square. The true normalized overlap
is $0.129764$. The full test gives
$Z_m=(1+\sum_{j\ge1}\lambda_j^{2m})^{1024}$.

| Test | Numerical result |
|---|---:|
| Full right-end replica swap, upper bound on acceptance | 0.00016111 |
| Cycle upper bound on correlation, $m=8$ | 0.200123 |
| Cycle upper bound, $m=16$ | 0.161148 |
| Cycle upper bound, $m=24$ | 0.149923 |
| Scalar pair, normalized overlap | 0.129764 |

The acceptance bound is the Hellinger affinity of the two
matchings, raised to the number of copies. For a quadrature
matrix $A_{ij}=\sqrt{w_i k_{ij}w_j}$ the single-copy affinity
is $\mathrm{tr}[(AA^*)^2]$ by expansion in four indices.
The scalar quadrature tables have positive ordered two-by-two
minors at both tested orders, so (1) is sharp on those tables.
This is a numerical sign check, not a proof on the continuous
domain. The copies model nuisance channels. They do not implement
four-dimensional interacting dynamics.

**Four-dimensional Gaussian ends.** Use three independent
colors of the Dirichlet example in [boxes.md §5](boxes.md#5-an-end-to-end-test-using-only-two-predictions).
For each transverse mode $j$ let $\rho_j$ be the correlation of
its two facing sites. The normalized Hermite basis for a Gaussian
pair has singular values $\rho_j^l$ in degrees $l\ge0$.
Independence gives $Z_m=\prod_j(1-\rho_j^{2m})^{-3}$. At side
128, using $MB$ for scalar mass times physical side, the
following are bounds on correlation before capping at one.

| $MB$ | Exact maximum rounded | $m=1$ | $m=2$ | $m=4$ | $m=8$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.48490 | 89.09946 | 0.91571 | 0.57922 | 0.52030 |
| 16 | 0.10634 | 1.61075 | 0.25351 | 0.14361 | 0.11751 |
| 20 | 0.06403 | 0.90391 | 0.16336 | 0.08929 | 0.07160 |

At $MB=16$ four rounds already put the bound below $5/32$.
This tests one shape and size. Checking one row does not
establish (3) over the list. In a **single** fixed-size Wilson
brick, [anchor.md §3](anchor.md#3-a-conditional-four-dimensional-wilson-example)
also exhibits a limiting correlation above threshold at weak
coupling. A uniform theorem must use the physical scaling of
the enlarged box.

Run `python3 -B -W error check_replica.py`. The script also tests
nonreversible end tables, conditional cycles and the decrease in
weighted rejections on coarsening. Computations are floating-point
checks, with no certified error enclosures.
