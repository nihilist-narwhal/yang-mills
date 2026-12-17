# A single gapless control with hidden orientations

[Map](proof-map.md) · [Color calculation](tensor.md) · [Checks](check_joint.py)

**Result and scope.** One four-dimensional model exhibits all of the
following at once.

* A persistent quadratic transverse mode survives averaging over
  a physical time window. Weak raw observations reveal a vanishing
  fraction of its residual variance. Strong ones recover it with
  mean squared error $O(a^2/L)+o_L(a^2)$, where $L$ is the physical
  side and $a$ the mesh.
* The free curvature satisfies the two-leg and centered-pair
  estimates of [tensor.md](tensor.md) throughout the interior range
  of scales. Exact Gaussian integration preserves the singlet rule.
* Every bounded-degree polynomial of the raw window data loses
  the mode in the continuum limit. Degree can be any fixed integer.
  Locations, coefficients, number of terms and cancellations are
  unrestricted. A remote pin may supply arbitrary coefficients.
* A prescribed long orientation path fails. A nonlinear decoder
  using short detours at each step succeeds.

This is a **comparison experiment**. Its physical sector is free
Maxwell curvature in three copies. The observation apparatus uses
compact phases, local random orientations and redundant orientation
readings. It is neither the SU(2) Wilson law nor a construction of
interacting Yang–Mills. The exponents below are chosen to make
the obstruction testable. In particular the erasure rate is tuned.
We test the weak and strong raw channels of window.md, without
assuming its exact two-slice regression identity for these readings.

## 1. One probability space

Take a periodic $N^4$ lattice, $N$ even, $a=L/N$, $L>8$ fixed first.
On positive links take three colors of real potentials $A_e^c$.
Each direction and color is an independent mean-zero Gaussian
free field with covariance $G=(-\Delta)^+$ and the constant
mode deleted. This is the Euclidean Feynman gauge. Physical tests
use curls $F=dA$ and invariant contractions. The covariance of
each color of $F$ is the orthogonal projection onto exact curls,
by the Fourier symbol of $d$. No physical positivity claim is
needed for the time component of the gauge-fixed potential.

Put independent fair signs $s_x$ and independent uniform phases
$\theta_x^c$ on vertices. For each positive edge $e=(x,y)$ put
$$
 U_e^c=\exp\{i s_x(A_e^c/\sqrt\beta+\theta_y^c-\theta_x^c)\},
 \qquad T_e=B_e b_e s_xs_y .                                   \tag{1}
$$
The $B_e$ are independent Bernoulli survival flags with erasure
probability $p=N^{-9/10}$, and $b_e$ independent uniform amplitudes
on $[1/2,1]$. All auxiliary families are independent of the field
and of one another. Use $\beta=C_0\log N$ with $C_0$ sufficiently
large. The raw data consist of the real and imaginary parts of
$U$ and the real $T$. An observation at precision $t$ adds
independent normal noise of variance $1/t$ to each real coordinate.

The signs exchange a local frame with its negative. They are a
discrete symmetry, not a claim of local SU(2) invariance. The
potential shifts are absorbed by the uniform phases. On disjoint
contractible cubes any function of the internal raw data, averaged
over the auxiliary variables, becomes an even function of the
local curls on that cube. This follows by gauging away a tree
and reversing all signs and phases there. Auxiliary randomness
on vertex-disjoint sets is independent.

**Across scales.** For a cube of side $k$ and a remote set of
faces at distance $R$, $k\le R\ll N$, the linear curl transmission
is $\rho\le C(k/R)^2$ and the centered singlet norm is $\rho^2$.
The proof of [tensor.md §§1–2](tensor.md#1-the-shared-boundary-calculation)
works on the torus by the same local extension and harmonic
estimates. Simultaneous inversion also removes the linear term
and retains the quadratic extremizer. These are upper bounds
for internal raw tests against disjoint remote raw tests in
contractible boxes, by averaging (1) and contraction. The
centered product of two centered squared curl magnitudes has
exterior response $O(r^{-4}R^{-4}+R^{-8})$, with $r$ one plus
the separation. These bounds concern local data. Noncontractible
phase loops require extra holonomy variables.

For nested Gaussian boundary data, eliminating intermediate
variables is exact Gaussian integration. For example use the
tangential curls on successive cubical boundaries. They screen
inside from outside for curls. To see this, in the exact-curl
space split the kernel of the boundary restriction into interior
and exterior fields with disjoint face supports. A potential with
zero boundary curl is a gradient on the surface (a cubical
three-sphere). Subtract an extension of this gradient and split
the remaining potential, zero on surface edges, into the two
sides. Their curls have disjoint supports. Thus the conditional
Gaussian fluctuations split orthogonally. The projection maps
compose through the same boundary, and on chaos $j$ their
symmetric tensor powers compose. This persists across any
number of such shells. It tests Gaussian blocking and screening,
without any assertion that an interacting action closes under
blocking.

## 2. A transverse signal and a remote pin

Write $j$ for time. Use the spatial mode
$v(x)=\sqrt{2/N^3}\cos(2\pi x_1/N)$ on links in direction 2,
and let $X_j^c=\sum_x v(x) A_{(x,j),2}^c$. This linear combination
is a curvature test. In fact $v$ is a periodic difference in
direction 1, so summation by parts expresses $X$ through $F_{12}$.
Put
$$
 \omega=2\operatorname{arsinh}(\sin(\pi/N)),\quad
 Z_j^c=\sqrt{2\sinh\omega}\,X_j^c,\quad
 E Z_j^c Z_{j+h}^c =
 \frac{e^{-\omega h}+e^{-\omega(N-h)}}{1-e^{-\omega N}}
 =:g_h,\quad 0\le h\le N .                                   \tag{2}
$$
This is the periodic inverse of the one-dimensional massive
difference operator. Let $J$ be $m=\lfloor 1/a\rfloor$ consecutive
slices about the antipode of slice zero. Take
$H=|\bar Z|^2$ with $\bar Z=m^{-1}\sum_{j\in J}Z_j$.
For the pin $P$ we can give the full potentials with base time
zero and the raw spatial slice there. Their auxiliary randomness
is disjoint from the window. The target is $H-E[H\mid P]$.

Writing $V=\operatorname{Var}(\bar Z^1)$ and
$M=(m^{-1}\sum_{j\in J}g_j)^2/g_0$, regression gives
$$
                   E\operatorname{Var}(H\mid P)=6(V^2-M^2).
$$
In the successive limits $V\to\coth\pi$ and
$M\to(\sinh\pi)^{-2}/\coth\pi$. The residual stays strictly
positive. By (2) the squared norm of the change in $Z$ over the
window is $O(1/L)$ in expectation, and likewise for its squared
magnitude by Gaussian moments. This is a persistent time signal.

At infinite time for each nonzero spatial frequency the centered
color square has transfer factor $e^{-2\omega h}$. After dividing
by the temporal mesh its lowest such energy here tends to
$4\pi/L$. The infinite-volume free theory really has zero edge.
For example the transverse magnetic two-point kernel gives
one-particle dispersion $|k|$ after rescaling. On any open band
of small nonzero momenta the magnetic curl has nonzero spectral
weight, with polarization factor proportional to
$(k_1^2+k_2^2)/(2|k|)$ for $F_{12}$. Smearing in that band and
contracting two colors with the invariant dot product gives
singlet two-particle energies arbitrarily close to zero. Smooth
compact position tests approximate these vectors by truncating
Schwartz smears. The finite-volume mode is a diagnostic of this
spectrum, not a fixed compact word in the interacting campaign.

## 3. Both observation endpoints

Use the raw links with endpoints in the window, or enlarge to
all links away from the pinned spatial slice, at weak precision.
At $t_0=a/\log(1/a)$ the fraction of the conditional signal
variance gained tends to zero. Give the decoder all signs,
amplitudes, flags and pin phases first. These disclose no more
field information given $P$. Rotate back the observations by
the known signs. Per color the remaining experiment is the
ordinary circle gauge average with independent phases off the
pin and unit-length signals.

Here are details of the weak estimate. For standardized readings
at fixed radii, the normalized angular likelihood has mean one
relative to the uniform reference. The radii law is signal
independent. In the square of the gauge-averaged likelihood,
integrating each angle gives $1+k_e$ with
$|k_e|\le Ct r_e^2 e^{C\sqrt t r_e}$ and zero average over
either free endpoint phase in one replica. This follows by
subtracting one from each of the two normalized exponential
likelihoods before multiplying. Thus only edge sets with no
free leaf survive. Integrate radii independently to charge
$Ct$ per edge. Connected terms off the pin have at least four
edges. Those touching it have at least three. There are at
most $C^l$ connected sets of size $l$ per root. Summing products
over components gives a uniform chi-squared bound relative to
the reference of
$$
        \exp[C(N^4t^4+N^3t^3)]-1=o_L(1).
$$
The three colors cost a fixed power. Thus the field and readings
are close in total variation to conditional independence with
a fixed reference, also averaged over the pin. For bounded
targets the expected squared change of posterior mean tends
to zero by the bounded Bayes-risk variational formula. Truncate
$H$ first and use uniform Gaussian moments to remove truncation.

**Strong reading.** At $t=C_1\beta$ classify each observed
$T_e$ by thresholding at $\pm1/4$. For large $C_1 C_0$ every
flag and every surviving relative sign is correct except with
probability $O(N^{-10})$ by a union bound. Use one extra time
slice on either side of $J$, still away from the pin. For
each edge needed to synchronize the window signs, take the
edge itself and the six length-three detours around its
incident squares. They are edge-disjoint. We can use spatial
edges within $J$ and the time edges joining its slices. The
probability **any** required edge has no surviving route is
at most
$$
              C N^4 p[1-(1-p)^3]^6=O(N^{-2.3}).
$$
Hence all signs in the window are known up to one global sign.
Multiply the surviving signs, without multiplying amplitudes.
No error accumulates along the chosen routes on this event.

Conjugate the noisy phases into the common frame and normalize
each to unit modulus. In that frame each phase error $\xi_e^c$
before wrapping has the law of the principal angle of
$1+(N_1+iN_2)/\sqrt t$ for independent standard normals.
It is symmetric, has second and fourth moments $O(1/t)$ and
$O(1/t^2)$, and fixed small-angle tails $O(e^{-ct})$.
One can couple these errors independently of the field and
the orientation readings by rotating the isotropic noises.
Taking the product around each oriented spatial 12 plaquette
eliminates the vertex phases. The principal angle times
$\sqrt\beta$ then gives, up to the common sign,
$$
                          d(A+\sqrt\beta\,\xi).
$$
Indeed each Gaussian curl has variance at most one and the
union probability of any wrapping error is $O(N^{-10})$
for large constants. Summation by parts therefore recovers
$\bar Z$ plus an error with component variance
$O(\beta\sinh\omega/(tm))=O(a^2/L)$ and fourth moment bounded
by a constant times the square of this bound. Crucially the
plaquette noises are curls of the **same link noises**. Treating
the plaquettes as independently noisy would lose this estimate.

Square the result and clip at $C\log N$, returning zero if
routes fail. Compare to the ideal globally aligned estimate
on success. On failure the clipped risk is bounded by the
failure probability times $O(\log^2 N)$ plus a Gaussian tail,
by also clipping the true target for this comparison. Thus
$$
 E\operatorname{Var}(H\mid P,\text{strong readings})
                   \le C a^2/L+o_L(a^2).                       \tag{3}
$$
The same reconstruction with no added noise produces a true
raw-data observable at squared distance $o_L(a^2)$ from $H$.
All endpoint claims persist for this observable by projection
and the triangle inequality. This tests readability over a
window, not the exact regression defining the Wilson target.

## 4. A fixed polynomial degree cannot recover the signal

Let $G_*$ be any real polynomial in the raw links of the
padded window of total degree at most a fixed $d$, with
coefficients measurable from $P$, and $\|G_*\|_2\le1$.
Use the same notation $P$ for the data at time zero, always
outside the padded window. Then
$$
      \sup_{G_*}|E[(H-E[H\mid P])G_*]|\longrightarrow0          \tag{4}
$$
as $N\to\infty$ at fixed $L$. The same statement holds for
polynomials of the noisy readings by first integrating the
independent noises. We give the proof since controlling terms
with multiple disconnected components is essential here.

### 4.1 Fourier support and cost of exposing a few labels

First average over signs, phases, amplitudes and flags in the
window. This contracts the norm, preserving the pairing, and
gives for each fixed pin a finite sum
$$
                G(A)=\sum_n c_n e^{i n\cdot A/\sqrt\beta},
                       \qquad \|n\|_1\le d .
$$
Here $n$ is integral, indexed by oriented positive edges and
color. Each color current has zero divergence by the phase
average. Group the active labels ($n_i\ne0$) into components
by joining any whose base sites are at sup distance at most
$2d+2$. A component has bounded diameter depending only on $d$.
Each has zero sum in each direction and color, by testing
divergence against local coordinate functions. Flipping the
signs of all $n_i$ in **any** component preserves $c_n$.
Indeed a raw monomial has at most $d$ edges, counting the
$T$ factors as well. Each of its connected pieces meets at
most one active component. Flip all vertex signs on the
pieces meeting the given component. The $T$ factors stay
fixed, all the corresponding oriented frequencies reverse,
and the phase constraint stays satisfied. This works term
by term even if a component includes several raw pieces.

Write $E_P$ for conditional expectation given the pin.
If a set $S$ of at most $d$ active labels is specified,
also specify their nonzero frequencies. We may additionally
specify zero frequencies at a bounded number of nearby
labels $B(S)$ outside $S$. Call the restricted Fourier sum
$G_{S,n_S}$, suppressing the zero restrictions. For any such
deterministic prescriptions with boundedly many variants,
$$
   \sum_{S,n_S} \|G_{S,n_S}\|_{2,P}^2
      \le C_d\beta^{C_d}\|G\|_{2,P}^2.                         \tag{5}
$$
Indeed the conditional covariance $C$ of the window potentials
is bounded below by $cI$. The full covariance dominates $1/16$
times projection off the constant mode in each species.
Restriction to the pin and window loses only a fixed factor
by their volume fraction. Taking the Schur complement
preserves the lower bound. Write the conditional vector as
another Gaussian plus independent coordinate normals of
variance $c$. Fix the other Gaussian. In each independent
coordinate the functions $e^{ijx/\sqrt\beta}$, $|j|\le d$,
have coefficient functionals of norm at most $C_d\beta^{C_d}$.
For example, changing basis to
$e^{-idx/\sqrt\beta}[\sqrt\beta(e^{ix/\sqrt\beta}-1)]^k$,
$0\le k\le 2d$, gives a uniformly nonsingular Gram matrix
by convergence in second norm to the powers of $ix$.
The change of basis has only polynomial cost.

On the product law, subtract the mean in every coordinate
of $S$ by the product of the commuting centering projections.
This does not change the requested nonzero Fourier coefficients.
Extract the prescribed coefficients on $S\cup B(S)$, and
restore their unit modulus factors. The preceding functional
bounds apply by tensor products. The sum of squared norms of
the centering projections is at most $2^d\|G\|^2$ on this
independent law, since in the orthogonal decomposition by
coordinate subsets every term has at most $d$ coordinates.
Sum and integrate the other Gaussian. This proves (5), with
no factor for the number of locations. In particular we may
expose whole components by specifying their active labels
and requiring all other labels in their fixed neighborhoods
to vanish.

### 4.2 Conditional Gaussian estimates

Write $m_P=E_P A$, $z=E_P\bar Z$, and let
$u_i=\operatorname{Cov}_P(A_i,\bar Z)$ be a three-vector.
Uniformly on the padded window,
$$
 |u_i|\le C_L/N,\quad |u_i-u_{i'}|\le C_{L,d}/N^2
$$
for a bounded translation within a species. Indeed (2) gives
a spatial mode of size $O(N^{-3/2})$ multiplied by
$O(1/\sqrt\omega)$, changing by a relative scale $O(1/N)$
per step in the absolute bound. The pin subtraction has
the same estimates by Gaussian regression. Hence for each
exposed component $B$,
$$
                   |n_B\cdot u|\le C_{L,d} N^{-2}.             \tag{6}
$$

On pins of probability tending to one,
$|z|\le \log N$ and $\sup_i |(m_P)_i|\le C N^{-1}\log N$.
For the second assertion, a spatial Fourier mode of nonzero
centered index $k$ has variance at most $CN/|k|$ on one slice
and its correlation coefficient to the pin is bounded by
$C e^{-c|k|}$ at the indicated separations, by the periodic
formula with $\cosh\omega_k=1+2\sum_i\sin^2(\pi k_i/N)$.
The spatial zero mode has slice variance $O(N)$ from summing
nonzero temporal frequencies. Divide the sum of predicted
variances by $N^3$ and use Gaussian tails and a union bound.
In particular the conditional covariance differs from the
unconditional one entrywise by $O(N^{-2})$.

For different components $B,D$ with base representatives
$x_B,x_D$ we have
$$
 |n_B^T C n_D|\le C_d K(x_B-x_D),\qquad
 K(x)=(1+|x|)^{-3}+N^{-2},\qquad \sum_x K(x)^2\le C.          \tag{7}
$$
Use the zero sums in $B$ and the gradient bound
$|\nabla G_{\rm free}(x)|\le C(1+|x|)^{-3}$ on the periodic
Green function. For completeness decompose the Fourier
multiplier $(e^{it_j}-1)/(4\sum\sin^2(t_i/2))$ into smooth
dyadic shells of radii $h$ down to $1/N$, omitting zero.
The shell kernel is bounded by $C h^3$ by counting frequencies.
Four summations by parts in a maximal spatial or temporal
direction improve this to $C h^3(1+h|x|)^{-4}$ since the
fourth finite differences of the cut multiplier are
$O(N^{-4}h^{-5})$ and the periodic phase difference has
size comparable to $|x|/N$. The last bounded number of modes
cost $O(N^{-3})$. Sum the shells, using periodic distances.
The correction for the pin fits in (7). No summability of
$K$ to the first power is being assumed.

### 4.3 Propagate an odd factor until it meets its partner

For each frequency the conditional pairing with $H-E_P H$
multiplies its expected exponential by
$$
      2i\,z\cdot(n\cdot u)/\sqrt\beta
                       -|n\cdot u|^2/\beta.                   \tag{8}
$$
This is Gaussian differentiation. Expand the linear factor
over one marked component, and the square over two ordered
marked components, possibly the same. Each factor costs
$C_L N^{-2}$ by (6). If both marks are on one component,
sum that component's labels using (5) and Cauchy–Schwarz.
Its $O_d(N^4)$ placements cost $O_d(N^2)$, so this case
contributes at most $C_{L,d}\beta^{C_d}N^{-2}\|G\|_{2,P}$.

For distinct marks start with the first marked component in
a set $I$. Keep the second mark, if any, outside $I$ until
reached. While $I$ carries precisely one mark, write
$$
    h_I=i n_I\cdot m_P/\sqrt\beta
             -n_I^T C n_{I^c}/\beta.
$$
In the sum with its current restrictions and factors,
multiply the expected exponential by $1-e^{-h_I}$.
This leaves the sum unchanged. In the removed term the
mean on $I$ and all cross terms vanish from the exponential.
What remains is invariant under simultaneous reversal of
the frequencies in $I$ except for the single odd mark.
Prior cross terms in the expansion below are internal to
$I$ and even under that reversal. Component choices are made
from supports alone. The cancellation is over all signs of
the exposed frequencies **before** estimating coefficients.

Expand $1-e^{-h_I}$ in its absolutely convergent power
series, splitting each power into words in the mean term and
the individual cross terms to outside components. In each
word expose every newly touched component, once even for
repeated occurrences. A word using the mean gets a factor
$O_d(N^{-1}\log N)$ and stops. A word meeting the other mark
also stops. Otherwise adjoin all touched components to $I$
and repeat. Every continuing step adds a component, so there
are at most $d$ steps. When no outside component remains
only the mean term can contribute.

Here are details of the summation to avoid counting unspecified
components. In a cross factor expand $n_I$ over its components.
A first visit to a new component gives one edge from a previously
visited component at cost $C_d K(x-y)$ by (7). This includes
the first visit to the other marked component. Extra factors
are bounded by constants. For each resulting pattern, restrictions
only prescribe the components used, their frequency values and
the empty neighborhoods needed to make them components.
All other frequencies are left in the original expected
exponential. In particular there is no condition on the
number of unused components. For a word of length $l$, encode
each incidence by an existing component number or the next
new number, using at most $d$ numbers. Repetitions and their
order cost at most $C_d^l$, absorbed by $1/l!$. This gives
a finite total constant for the at most $d$ expansions.

Now apply (5) to these final sums for each pattern. A fixed
exposed set has only boundedly many assignments of component
numbers and shapes for fixed $d$. By Cauchy–Schwarz, the
placement cost of a connected tree is $O_d(N^2)$, since its
squared weights sum to $O_d(N^4)$ by summing leaves with
(7). If a second mark is still isolated, the cost is
$O_d(N^4)$ for two roots. Thus, apart from fixed constants,
powers of $\beta,\log N$ and $\|G\|_{2,P}$, the costs are

| Termination | Bound |
|---|---:|
| One mark, stopped by a mean | $N^{-2}N^{-1}N^2$ |
| Two marks joined | $N^{-4}N^2$ |
| Two marks still separate, stopped by a mean | $N^{-4}N^{-1}N^4$ |

All vanish. Average on good pins. On the complement use
$\|G_*\|_2\le1$ and uniform fourth moments of $H-E_P H$.
This proves (4). Constants depend on degree and do not justify
a growing-degree conclusion. In particular even taking all
fixed degrees successively **after** the continuum limit can
miss a signal accessible at every finite mesh.

## 5. Where this construction exploits a loophole

For a predetermined simple path of $l$ edges the orientation
transport is perfect if all edges survive. With only its $T$
readings, the squared optimal correlation with the endpoint
sign product is $(1-p)^l$ because any missing bond separates
the signs. The phase readings on a forest add no information
after averaging the vertex phases. This goes to zero for
$l\asymp N$. Yet a width bounded independently of $N$ suffices
for the decoder of §3, using one edge and six alternatives
for each step. It needs the nonlinear threshold and then an
unbounded number of compositions. The detours overlap and do
not violate the single-path estimate.

For a layer of $M$ orientation readings, even conditional on the
underlying signs the independent multipliers $B_e b_e$ have
variance bounded below at large $N$. The variance of a linear
combination with coefficients $c$ is at least $c_0\|c\|^2$,
while its second moment is at most $M\|c\|^2$. Through distinct
layers this gives norm loss at least a constant over $M$ per
layer for separately homogeneous linear transports, by the
same tensor argument as [walls.md §6](walls.md#6-arbitrarily-many-paths-through-narrow-sections).
Here coefficients and tests may use variables independent of the
selected multipliers given the latent data. The statement concerns
the $T$ readings. We do not identify the whole data law with
Wilson links.

There is a structural reason the detours work. The relative
orientation group in this experiment is discrete. A sufficiently
reliable local decision can have zero angular error on success.
[The continuous rotation bound](rotations.md) rules out this
way of passing a **single ordered SU(2) group element** through
successive independent sections of the Wilson field. It does
not rule out communication using additional states.

**Decision.** Even an extension to every fixed degree would
leave a genuine order-of-limits problem. The [two-path estimate](rotations.md#4-two-ordered-products-with-repeated-differences)
also handles repeated genuine differences under its section
hypotheses. The remaining question concerns the relative
labels and the combined use of many such readings. The controls here give
no implication from loss of transported orientation to a
positive physical mass.

## Checks

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_joint.py`.
The script checks seven disjoint paths, the exponents and the
pinned variance, simulates the orientation and phase readout
on a small torus, and checks the odd-factor cancellation over
signs of up to six connected components. Its finite calculations
test the derivations. The proof of (4) is for each fixed degree only.
