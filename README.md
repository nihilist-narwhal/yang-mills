# Yang–Mills existence and mass gap research

[Proof map](proof-map.md) · [Visual guide (PDF)](proof-map.pdf) · [Official problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)

[Seven stress tests](walls.md) · [Gapless controls](controls-gapless.md) · [Shared boundary and color singlets](tensor.md)

[Relative orientations and short-loop reconstruction](relative.md) · [Combined gapless experiment](joint.md) · [Nonlinear SU(2) path selection](rotations.md)

## Start here

The mass gap is open. The [proof map](proof-map.md) tracks the
logical dependencies. The [source assessment](sources.md) records
which outside inputs have been checked.

**Tall boxes and magnetization.** [Stop-loss comparison](E60-tall.md)
improves the charge-tail bound. Its tall-box cold limit is below
.050 at each fixed even twist length at least eight. The advantage
through the crossover is numerical and depends on the comparison.
[Magnetization matching](E61-magnet.md) can destroy cancellation
already at first order.

**A direct width comparison.** [E59](E59-aligned.md) replaces
the two independent squares by one rescaled charge. This preserves
the second moment and removes a linear-in-$\beta$ cost from a
positive-tail bound. The limiting bound is below .054 for every
fixed size. No uniform rate for growing boxes is known.

**Parity and switching in planar O(3).** The [sheet weight](E56-switch.md)
can grow without bound even at horizontal winding one. [Antipodal
matching](E57-parity.md) still captures every term below degree
$3L$. The [remaining term](E58-residual.md) starts strictly
negative and becomes positive at low temperature for each fixed
size. Its upper bound through the crossover is open.

**Winding and charge sectors.** [Widening](E54-winding.md) first
detects simultaneous winding in both directions at order
$\beta^{2L}$. The proposed pointwise comparison fails.
[Column rotations](E55-columns.md) give a bounded estimator for
individual charge traces and an explicit tail bound. The weighted
rotor comparison remains promising through width 16 in simulations.

**Rotor comparison.** [E52](E52-rotor.md) proves a discrete
comparison at matched mean and a certified rotor margin.
[Strip tests](E53-strips.md) show why the excited bands matter.
Purity can rise with spin even at the aspect ratio of the proposed
iteration. A weighted error estimate for the actual transfer is open.

**Stiffness and spin decay.** The [XY control](E49-countermodels.md)
also shows positive corrected twist gain at some sizes. In our
[replica calculation](E50-helicity.md) for planar O(3), the
fixed-size $\beta\to\infty$ stiffness loss exceeds $1/15$ at
every size. The temperature range is uncontrolled as size grows.
[Spin decay](E51-spin.md) follows under an exponential bound on
the raw twist deficit or stiffness, with different boundary conditions.

**Klein twist in the 2D O(3) comparison model.** [Two-replica
gluing](E47-klein.md) cancels bulk free energies. At each fixed
size, doubling eventually decreases the twisted ratio as $\beta$
grows. At $0<\beta\le1/2$, [winding loops](E48-loops.md) prove
doubling cuts the deficit by more than half for every $L\ge2$.
The low-temperature crossover and any transfer to Yang–Mills remain open.

**Yang–Mills blocks.** [Claude's drift proposal](https://github.com/nihilist-narwhal/yang-mills/blob/fa0cdf8f00396f9e441ca331f3df33f12912d1da/independent/10-hamiltonian-limit-theorem-and-lyapunov.md)
fails pointwise on [uniform flux](E44-flux.md). Averaging the
exterior gives a [Hamiltonian block estimate](E45-block.md).
A [direct Wilson argument](E46-wilson-block.md) bounds clusters
of high-action cubes on a spatial slice for every superposition
in the low-energy band, uniformly in the surrounding volume.
Slow modes within the low-action region remain uncontrolled.

**Symmetric pairs.** [Claude's double-well experiment](https://github.com/nihilist-narwhal/yang-mills/blob/acdb1e6f713974574459d0a3ed127413321bc3a6/independent/09-e41-barriers-and-the-hamiltonian-limit.md)
led to [a counterexample on SU(5)](E42-barriers.md) and
[a repair by one conditional variance](E43-refresh.md).
With the spatial lattice fixed, the repaired test recovers the
leading Hamiltonian gap as Wilson time is refined. The original
test already does this on the circle and on SU(2). The joint
space-time continuum limit remains open.

**Time reversal.** The [independent rotor obstruction](https://github.com/nihilist-narwhal/yang-mills/blob/25339c7d2a6b94cb4da141ef9046f46b953236d3/independent/07-review-e35-e37-and-metastability.md)
limits the full Euclidean Poincaré approach. [E41](E41-rotor.md)
shows that the time-symmetric additive class used by E30 recovers
the correct leading rotor mass. The corresponding symmetric
two-slice estimate is open on the Wilson trajectory.

**Averaged tests.** [Four conditional redraws](E38-redraw.md) recover
the full leading gap in the Gaussian singlet control. The same
test is [asymptotically exact on fixed smooth compact diffusions](E39-diffusion.md),
even on a double well where two redraws give no positive bound.
A [three-state bottleneck](E40-bottleneck.md) defeats any fixed
degree of increasing polynomial tests that omit the linear term.
The unresolved question is how the averaged error behaves while
interactions persist and the number of links grows.

**Curvature.** [E34](E34-sharp.md) proves the independent
branch's sharp Wilson Hessian conjecture by a Fourier transform
around one plaquette. [E35](E35-transfer.md) gives an explicit
strong-coupling transfer gap for compact connected simple groups.
For four-dimensional SU(2) its range is $0<\beta<3/16$.

**Which approach survives at weak coupling?** [E36](E36-vacuum.md)
rules out a pointwise vacuum-curvature hypothesis even for arbitrarily
long transfer steps. The [averaged criterion](E32-average.md) and
[its midpoint error](E33-midpoint.md) remain open on the interacting
physical trajectory. [E37](E37-seven-eighths.md) proves a sharp
seven-eighths guarantee in the Gaussian singlet control with free
spatial boundary. See also the [first independent review](E29-E32-review.md).

**Periodic criterion.** How large must
a periodic SU(2) lattice be before the [one-box purity test](E21-pairing.md)
can work at weak coupling? The [new neutral-sector estimate](E28-neutral.md)
rules out even a center-projected test on cubes with $\beta\ge A L^{16}$,
at times of order the side. The [winding barrier](E26-barrier.md)
also gives exponentially close levels across the eight flux sectors.
At fixed spatial size the [state count](E27-count.md) and
[one-loop noise law](E25-periodic.md) give finer diagnostics.

**The open step for this route** is to control the full interacting trace at
a bounded physical scale, with lattice side growing much faster.
See the [detector experiments](E22-E24-overview.md) and
[reading log](E21-reading.md). The alternative
[common-neighbor approach](E20-common-neighbor.md) works at strong
coupling or with very weak magnetic interaction.

For background see [local errors and center flux](cleaning.md),
[finite precision on the low band](finite-code.md),
[the soft-photon counterexample](softcode.md) and
[the bit that a slow signal protects](surviving-bit.md).

The first 18 commits reproduce the Yang–Mills directory of the
[original research branch](https://github.com/nihilist-narwhal/ising-conformal-invariance/tree/906033924b6936d5e676f4538d176eba37c28051/yang-mills)
at each revision through `9060339`. The commit IDs changed because
the directory became the repository root. The earlier Ising notes
are linked separately.

## Proof status

Green means established here within the stated scope. Yellow means
the conclusion depends on an unverified input. Red means open.
Numerical checks alone cannot turn a result green.

| Claim | Status |
|---|---|
| [Sharp Wilson Hessian](E34-sharp.md) | 🟢 All link configurations. Both endpoints attained on even SU($N$) grids |
| [Strong-coupling gap](E35-transfer.md) | 🟢 Physical transfer, periodic spatial sides ≥ 3, within stated ranges. 🔴 Continuum limit |
| [Pointwise vacuum curvature](E36-vacuum.md) | 🟢 Obstruction on regular orbits at all strides for SU(2), $\beta>13/25$ and large even cubes |
| [Block drift](E44-flux.md) | 🟢 Uniform flux violates the proposed sign for the ordinary cube action, including its boundary derivatives |
| [Averaged exterior](E45-block.md) | 🟢 Magnetic tail estimate on the low spectral subspace of the spatial SU(2) Hamiltonian |
| [Wilson blocks](E46-wilson-block.md) | 🟢 Exponential tail for large connected sets of high-action cubes under explicit parameters. 🔴 Mixing on the remaining region |
| [Klein twist](E47-klein.md) | 🟢 Exact gluing and fixed-size reversal at large $\beta$ in 2D O(3) |
| [Winding loops](E48-loops.md) | 🟢 All-size contraction for $0<\beta\le1/2$. 🔴 Low-temperature crossover |
| [Twist controls](E49-countermodels.md) | 🟢 Corrected XY gain can be positive. 🔵 Two quadrature orders |
| [Stiffness loss](E50-helicity.md) | 🟢 Replica split and fixed-size limit. 🔴 Growing-size error |
| [Spin decay](E51-spin.md) | 🟡 Exponential raw deficit implies spin decay in the specified limit. 🟢 Polynomial floor for the corrected deficit |
| [Rotor comparison](E52-rotor.md) | 🟢 Matched discrete means and linear rotor loss. 🟡 Physical application requires control of sector traces |
| [Sector tests](E53-strips.md) | 🟢 Purity reversal at high temperature and fixed-size widening estimate. 🔵 Width 3 and 4 spectra |
| [Winding](E54-winding.md) | 🟢 Exact leading cancellation and all-size width bound at $0<\beta\le1/2$. 🔴 Crossover |
| [Column rotations](E55-columns.md) | 🟢 Charge estimator and analytic tail. 🔵 Measured comparison margins at widths 4, 8 and 16 |
| [Sheet switching](E56-switch.md) | 🟢 Exact covariance and connected counterexamples to a bounded switching weight |
| [Parity](E57-parity.md) | 🟢 Stiffness comparison at both temperature extremes for fixed size. 🔵 Crossover samples |
| [Residual](E58-residual.md) | 🟢 First surviving coefficient at degree $3L$. 🔴 Uniform upper bound |
| [Aligned charge tails](E59-aligned.md) | 🟢 Fixed-size limiting cost below .054. 🔵 Sampled crossover. 🔴 Joint scale limit |
| [Tall rectangles](E60-tall.md) | 🟢 Stop-loss inequality and limiting bound. 🔵 Finite-temperature margin |
| [Magnetization](E61-magnet.md) | 🟢 Exact sign reversal under matching at high temperature and conditional XY moment bound. 🔵 Matched samples |
| [Time-even barriers](E42-barriers.md) | 🟢 At fixed graph, SU($N$) with $N\ge5$ defeats the original pair criterion under Wilson time refinement |
| [One conditional redraw](E43-refresh.md) | 🟢 Fixed-graph Hamiltonian limit for E42's groups. 🟡 Physical application needs uniform vacuum control |
| [Symmetric pair readings](E41-rotor.md) | 🟢 Sharp leading rotor mass despite winding. 🟡 Wilson application requires a symmetric pair bound |
| [Four and five redraws](E38-redraw.md) | 🟢 Gaussian mass ratio tends to one at fixed stride in the ordered free-cube limit |
| [Smooth diffusion](E39-diffusion.md) | 🟢 Full spectral supremum at small steps on a fixed compact system. 🔴 Uniform physical limit |
| [Rare middle state](E40-bottleneck.md) | 🟢 Degree obstruction for increasing polynomial majorants without the one-redraw term |
| [Averaged mass estimate](E37-seven-eighths.md) | 🟢 Gaussian singlets, weak coupling first on fixed free cubes. 🔴 Joint scaling regime |
| [Gauge Hessian cost](E29-ward.md) | 🟢 Uniform on simple graphs. Uses the independent branch's radius-two convention |
| [Euclidean to physical gap](E30-transfer.md) | 🟢 SU(2) for $\beta<3/[4(2+\sqrt6)]$ and spatial periods ≥ 3. See E35 for a stronger range |
| [Three-step bridge](E31-bridge.md) and [averaged test](E32-average.md) | 🟡 Physical application needs a uniform bound. 🟢 Product rules and exact rare-event example |
| [Midpoint cancellation](E33-midpoint.md) | 🟢 Identity and smooth diffusion limit. 🔴 Wilson bound at physical stride |
| [Growing cubes and low neutral states](E28-neutral.md) | 🟢 Finite SU(2) bounds for $\beta\ge A L^{16}$. [Checks](check_periodic.py) |
| [Small winding-sector splittings](E26-barrier.md) | 🟢 Upper bounds in the same regime |
| [Periodic trace](E25-periodic.md) and [state count](E27-count.md) | 🟢 Fixed lattice weak-coupling asymptotics |
| [One-box criterion](E21-pairing.md) | 🟡 Requires the stated purity input. 🔴 Physical-scale estimate and continuum passage |
| [Common neighbor in every volume](E20-common-neighbor.md) | 🟢 Restricted coupling ranges |
| [Optimal erasure of a prescribed event](coupling.md) | 🟢 Classical pair law on standard Borel spaces |
| [Common neighbor for independent slices](midpoint.md) | 🟢 Finite SU(2) graphs with zero magnetic action at the stated stride |
| [Erasure with a magnetic interaction](magnetic.md) | 🟢 Specified one-square and two-square Wilson models |
| [Gap from a common neighbor](coupling.md) | 🟡 Requires uniform control in the interacting theory, reconstruction and totality |
| [Exact cancellation at the final observation precision](observation.md) | 🟢 Established |
| [Early angular bound for SU(2)](early.md) | 🟢 Established |
| [Early scalar bound and combined prediction estimate](nested.md) | 🟡 Conditional on the [ultraviolet source estimates](scalar.md) |
| [Fixed-pin decay rate equals the spectral edge after normalization](fixed-pin.md) | 🟡 Conditional on reconstruction and bounded approximations |
| [Microscopic patch information bound](patch.md) | 🟢 Finite SU(2) Wilson estimate. 🟡 Application to cutoff words uses bounded approximations |
| [Averaging over time and raw link observation endpoints](window.md) | 🟢 Finite SU(2) estimates under the stated scaling |
| [Strong measurement and stochastic spectral comparison](walls.md#an-exact-comparison-at-the-strong-endpoint) | 🟢 Finite SU(2) comparison under the window scaling |
| [Overlapping paths through narrow sections](walls.md#6-arbitrarily-many-paths-through-narrow-sections) | 🟢 Finite SU(2) Wilson estimate for the specified crossing classes |
| [Nonlinear choice of one ordered transport](rotations.md) | 🟢 Finite SU(2) Wilson estimate conditional on the relative links, with the section restrictions stated there |
| [Joint mixing of two selected transports](rotations.md#4-two-ordered-products-with-repeated-differences) | 🟢 Finite SU(2) estimate for the specified section and rotation conditions. High probability for distinct parallel selections of bounded width |
| [Length-six reconstruction of the spatial orbit](relative.md#1-a-length-six-generating-set-up-to-the-center) | 🟢 Almost surely up to three winding signs on a finite SU(2) spatial torus |
| [Cost of the relative winding signs](relative.md#3-spending-the-three-bits-once) | 🟢 Finite entropy bound averaged over the position of the pin |
| [Gap test from local relative data](relative.md#4-the-gap-test-can-use-only-the-short-loop-arrays) | 🟡 Same spectral rate under the stated hypotheses, including bounded invariant witnesses |
| [Disagreement after a coupled update](disagreement.md) | 🟢 SU(2) obstruction in a shrinking physical collar |
| [Second moment of remote sensitivity](scramble.md) | 🟢 Finite whole-box estimate and thin SU(2) color application |
| [Tuned SU(2) corner](corner.md) | 🟢 Near-perfect correlation in the stated weak-coupling regime and exact separation of the extra color direction |
| [Local errors and topology](cleaning.md) | 🟢 Finite SU(2) commutant and strong-noise discrimination limit. 🔴 Link to physical persistence |
| [Finite precision erasure](finite-code.md) | 🟢 Engineered channel on a low transfer band, including a reference system |
| [Bit protected by slow decay](surviving-bit.md) | 🟢 Stationary pair inequality. 🟡 Gap implication under reconstruction and totality. 🔴 Physical erasure |
| [Soft photons and separated detectors](softcode.md) | 🟢 Gapless comparison in free Maxwell theory |
| [Hidden orientation partner](partner.md) | 🟢 One-site symmetry and limiting rate equality. 🔴 Extended spatial lattice |
| [Time-dependent background](response.md) | 🟢 Quadratic determinant in the specified background gauge only |
| [Positive sum for the spectral edge](memory.md) | 🟢 Spectral identity. 🟡 Application assumes reconstruction and totality. 🔴 Uniform decay |
| [Delayed response of a size reading](delayed.md) | 🟢 Reduced SU(2) transfer result. 🔴 Control over spatial volumes |
| [Commutator and magnitude](valley.md) | 🟢 One-site SU(2) transfer asymptotic in the specified symmetry sector. 🔴 Volume-independent rate |
| [Spatial fluctuations](holonomy.md) | 🟢 Sign and scaling for a static Gaussian determinant only |
| [Surface rotations and a collective scalar](surface.md) | 🟢 SU(2) rotation estimate and successive-limit obstruction. 🔴 Physical scaling |
| [Exit from high-correlation events](escape.md) | 🟢 Finite conductance inequality. 🟡 Physical implication under the stated hypotheses. 🔴 Wilson exit estimate |
| [Replica test with boundary updates](collar.md) | 🟢 Finite variance inequalities. 🟡 Implication under reconstruction and approximation. 🔴 Post-update Wilson bound |
| [Replica swap and cycle certificate](replica.md) | 🟢 Finite identities. 🟡 Physical implication uses reconstruction and approximation. 🔴 Uniform Wilson cycle bound |
| [Whole-box dynamics and two-copy experiment](redraw.md) | 🟢 Finite inequalities. 🟡 The physical consequence uses the fixed-pin hypotheses |
| [Exterior color in a Wilson box](anchor.md) | 🟢 Fixed-size SU(2) weak-coupling example. 🔴 Averaged physical end overlaps |
| [Minimum twist and signed cancellation](twist.md) | 🟢 Finite SU(2) bound for slow stochastic modes. 🟡 Link to physical predictions uses the fixed-pin hypotheses |
| [Resampling overlapping boxes](boxes.md) | 🟢 Finite SU(2) inequality. 🔴 Clearing its threshold at a fixed physical size |
| [Information in a complete block](blocks.md) | 🟢 Finite Wilson bound with noisy neighboring history in a short scale range |
| [Dense slice with all previous readings](blocks.md#4-a-test-that-would-cover-the-dense-slice) | 🟢 Gaussian curl comparison. 🔴 Wilson shell contraction open |
| [Adaptive separated measurements](adaptive.md) | 🟢 Finite Wilson bound by number actually read. 🟡 Larger query budgets require smooth-stencil replication |
| [Scattered groups of requested traces](sparse.md) | 🟢 Sparse sampling representation for Wilson. 🔴 Comparing joint conditional laws open |
| [Handedness in a noisy block](noise-loops.md) | 🟢 SU(2) Wilson threshold in a small power range of block radii |
| [Fixed positive noise on the entire slice](noise-loops.md#4-all-sites-one-local-target) | 🟢 Loses every bounded fixed-patch invariant target. 🔴 Physical targets open |
| [Joint gapless control](joint.md) | 🟢 Comparison model only. No Wilson conclusion |
| [Local sums and separated products](walls.md#7a-different-scales-in-the-same-product) | 🟡 Conditional on ultraviolet estimates and bounded approximations |
| [Centered pair across one boundary](tensor.md#3-a-finite-wilson-transfer-with-a-scale-cutoff) | 🟢 Finite SU(2) Wilson comparison with a small scale range and explicit error |
| [Extend the pair estimate to polynomial distances](tensor.md#4-how-much-extension-would-actually-suffice) | 🔴 Open. 🟡 Together with the other inputs this would cover all polynomials through degree nine |
| [Bound the intermediate observation cost](window.md#4-a-direct-experiment-on-the-original-su2-links) | 🔴 Open |
| [Uniform positive loss on the fixed-pin path](fixed-pin.md#4-a-single-open-probabilistic-estimate) | 🔴 Open |
| [Remaining integrated information bound](flow.md#6-a-scale-by-scale-diagnostic) | 🔴 Open |
| [Far-boundary recovery estimate](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm) | 🔴 Open on the moving-cut route only |
| Four-dimensional Yang–Mills mass gap | 🔴 Open |

**Latest test.** [Count touching neighborhoods once](blocks.md).
For SU(2) a growing cube, including all its links, has a bound
on information shared with the exterior. It survives nearby noisy
readings in a limited scale range. A shell argument covers a whole
dense slice for a massless comparison law. Extending that argument
to the interacting Wilson posterior remains open.

**Adaptive questions.** [Can earlier answers unlock a distant reading?](adaptive.md)
Compare an adaptive observer on a single lattice with one who
receives answers from a fresh lattice at every step. Replacing
the earliest answers first gives a Wilson bound independent of
menu size. A stronger conditional argument uses reflection
positivity on every possible future product of separated queries.
Closely spaced readings and field-dependent selection remain open.

**Scattered observations.** [Which readings actually need the field?](sparse.md)
Gaussian noise lets us generate many readings from a common law.
The remaining loops form small groups. In an independent link
model, choosing color frames after seeing the groups erases
a global twist. A dispersed parity example shows why the joint
response of the groups matters. The Wilson proof still needs to
control that response and the field-dependent selection.

**Local threshold.** [Noise on short loops](noise-loops.md) separates
relative alignment from absolute handedness. A block can pool
a sign that every fixed neighborhood loses. At fixed positive
noise even the whole array cannot read a bounded microscopic
observable in the weak-coupling limit. The [decoder experiment](check_noise_loops.py)
uses synthetic weak links.

**Where the signal could hide.** [Relative orientations](relative.md)
on overlapping sets of five spatial routes give traces of
length four and six. Taken together, they reconstruct the
SU(2) spatial slice almost surely up to three signs. Under
the fixed-pin hypotheses with invariant witnesses, the
spectral rate is accessible from these arrays alone at two
cuts, averaging where the remote pin is placed. The remaining
difficulty is controlling arbitrary functions of all those
readings. Bounding the length of each loop cannot do it.

**Current lead.** A persistent signal would have to survive
[averaging across a physical window](window.md). Independent
measurement errors then give a test at the squared mesh scale.
For a second experiment that measures the actual links, gauge
symmetry controls weak observations and the single-link Wilson
law controls strong ones. The open step is to bound the gain
between the two. [The patch bound](patch.md) rules out decoding
the prediction on a few sufficiently small, separated patches,
even with the remote pin.

**What the joint test changes.** A [single gapless model](joint.md)
passes both raw-noise endpoint checks and the Gaussian singlet
and pair estimates. Its collective signal escapes every fixed
polynomial degree. A nonlinear choice of detours recovers it.
For the Wilson action [continuous rotations](rotations.md)
suppress this strategy when each section passes a single
ordered group element with the stated equivariance. The [two-path extension](rotations.md#5-actual-parallel-choices-in-bounded-wilson-sections)
also controls distinct choices through bounded sections with
high probability. The local reconstruction result uses overlapping labels
in all directions. A single strip need not have this property.

**What remains after the tests.** [The section estimate](walls.md#6-arbitrarily-many-paths-through-narrow-sections)
limits how much information a sum of overlapping paths can
carry through narrow layers. Under additional source hypotheses
we can also exclude fixed-range polynomial sums and products
of a fixed number of sufficiently separated plaquettes.
[The tensor calculation](tensor.md) gives a centered pair
estimate at short distances. Extending a weaker version across
the interval up to a power of the inverse mesh would let us
combine local and distant terms through degree nine under the
other hypotheses. Broad networks and growing degrees are also open.
[Two comparison models](controls-gapless.md) show why the
noise endpoints and the failure of local sums alone are
insufficient to infer a physical gap.

**Underlying reduction.** [Hold the far slice fixed](fixed-pin.md) and
propagate the prediction of a time difference away from the
word. Bounded probes on the opposite side detect the energy
edge even if the original word has divergent cutoff variance.
Under the specified source and reconstruction assumptions,
the asymptotic prediction loss gives an equivalent gap test.
This path needs no separate far-recovery bound. Its open
estimate concerns successive losses of the same prediction.
[An obstruction to rule out](fixed-pin.md#5-a-falsifiable-consequence-of-a-zero-gap)
takes place throughout a physical time window.

**Early observation result, conditional on ultraviolet source estimates.**
At fixed physical period the earliest noisy measurement of two
adjacent SU(2) slices has vanishing predictive power. This includes
the electric plaquette scalars. [The single-scale proof](scalar.md)
derives a small signed-tilt bound from the November manuscript's
source estimates. [The nested proof](nested.md) reaches unscaled
precision $t=a^{3/4+\epsilon}$ for every fixed $0<\epsilon<1/4$.
It uses the [angular and radial comparisons](early.md).
It excludes a set of remote pins whose probability is smaller
than every fixed power of the lattice spacing. Its effect on the
specified cutoff words vanishes. We do not claim a bound for
arbitrary exceptional pins or at the exponent $3/4$ itself.

[Following the entire observation path](flow.md) gives an
alternative to worst-case magnetic-field bounds. The estimate
combines independent copies without a volume penalty. In a fixed
open Wilson box at weak coupling, optimizing the input anew at
every precision gives the same limiting cost as a single
quadratic Gaussian mode. This fixed-box statement and the
early-precision result have different volume regimes. Neither
settles the full physical-volume problem. The remaining near-cut test is the
integrated cost beyond this early range. See [the two diagnostics](flow.md#6-a-scale-by-scale-diagnostic).

**Near contraction.** [Revealing the sum of adjacent slices](observation.md)
makes them independent at a finite observation precision.
A bound on the integrated response after projection onto
gauge orbits would control how much predictive variance is lost.
The strongest unprojected test can overestimate the response by
a factor growing with spatial volume, just from arbitrary gauge
frames. On a one-rotor control the projected bound was within
4% of the actual rate at the final precision.

**What is proved here.** [Open SU(2) boxes](open-box.md) have
optimal stationary near contraction with a gap asymptotic to
$2\sqrt{2}\pi/n$ in lattice units as the side $n$ grows in
a restricted weak-coupling window. This is a finite-size effect.
The proof does not reach a fixed physical box at logarithmic
running. [The new checks](check_near.py) cover all 1,155
transverse eigenvalues on boxes of sides one through six,
an isotropic one-square transfer limit and soft Gaussian modes.

**Alternative.** [Moving two cuts](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm)
gives a conditional gap criterion for raw gauge-invariant words.
Keep all the boundary data and move the near cut away from the
word. Measure the predictive variance it loses. Move the far cut
toward the word by the same distance and measure what it recovers.
The missing estimates are a uniform near contraction and a strict
bound on the fraction recovered in the physical limits. A Brownian
bridge inside each Wilson step reduces the first question to a
gradient inequality. The implication has no volume factor.

**The [controls](controls.md) change the choice of probe.** On
one spatial square at electric coupling 2048 and period 24, the
far cut recovers 3.3% for a raw plaquette and 96.4% for its
second time difference. A short time circle also exaggerates the
near contraction. No four-dimensional mass gap has been proved.

[Full Huang paper](references/huang-2612.02399v1.pdf) ·
[44-chapter guide](huang.md) · [Yang–Mills source assessment](sources.md)

## What we tested

| Question | Finding | Status |
|---|---|---|
| Can a two-copy move survive weak coupling? | On the six faces of a cube, distributing a change symmetrically along the other five faces reduces rejection from a positive limit to order $1/\beta$. | [Derivation](swap.md) and [simulation](cube.csv) |
| Does the idea have a four-dimensional version? | In a fixed Wilson box, subtract the conditional stationary point and normalize the conditional Hessian. Residual swap rejection is $O_B(1/\beta)$, and on a product chart the transformed mutual information is $O_B(1/\beta^2)$. | [Fixed-box lemma](box.md), no physical-scale bound |
| Can we keep just loop and pair traces on a cut? | On a three-loop $SU(2)$ slice a missing orientation bit makes two-step composition fail. In the electric control the lost fraction tends to 37.5% for one probe. One triple trace restores the full invariant label. | [Exact calculation](cut.md) |
| What would suffice in the continuum? | A lower bound on the squared overlaps of propagated states with translated probes, relative to the full heat signal. The factor of time in the test is sharp on a massless one-particle control. | [Conditional criterion](visibility.md), required lower bound open |

These are research notes with internal independent mathematical
review, not refereed results. No priority claim is intended.

## Cube control

Mean rejection probabilities over 20,000 independent pairs per row.
The symmetric move accounts for both ends of every group increment.
The left move transports on one side only. All three exchange the
same endpoint in different interior coordinates.

| Inverse coupling | Direct | Left | Symmetric | $\beta$ times symmetric |
|---:|---:|---:|---:|---:|
| 8 | 0.72137 | 0.16088 | 0.07597 | 0.608 |
| 32 | 0.73941 | 0.07685 | 0.01853 | 0.593 |
| 128 | 0.74318 | 0.03881 | 0.00465 | 0.595 |
| 512 | 0.74841 | 0.01929 | 0.00116 | 0.592 |

At 128 the standard errors are 0.00252, 0.00045 and 0.000065,
respectively. The analytic limiting rejection for the direct
swap is 0.7477845. This is one isolated cube with the exact
closed-surface constraint. Large inverse coupling here does not
implement the four-dimensional continuum limit.

## Proof graph and decision rule

The [three-time matrix inequality](proof-map.md#3-a-direct-euclidean-target-with-three-readings)
is an equivalent gap test in a reconstructed theory. The
[net loss across two moves](proof-map.md#b-compare-successive-net-losses-directly)
gives the same target on our cut geometry.

**Fixed-pin route.** Start at antipodal slices. Keep the pin
fixed throughout propagation at each fixed physical horizon.
The [exact rate formula](fixed-pin.md#3-exact-rate-including-signed-cross-correlations)
uses the bounded grid approximations in the proof of Lemma 33.1
of the November manuscript. Prove a uniform lower bound for
the accumulated log loss per physical time on a generating
family. The integrated observation estimate below would suffice
if established on this trajectory. The moving-cut estimate at
antipodes alone does not imply it.

**Local randomness.** A zero gap would produce persistent
predictions. [Window averaging](window.md#1-a-finite-window-inequality)
then constructs a particular additive function with order-one
variance and arbitrarily small gradient energy in units of
$\beta a^2$. A restricted Poincaré estimate for those functions
would suffice. An alternative is the integrated observation
bound of [window.md §4](window.md#4-a-direct-experiment-on-the-original-su2-links).
This route avoids using the early scalar estimate from the
two-slice approach. It still uses the same conditional
fixed-pin reduction.

**Two moving cuts.** Periodic reconstruction plus exact Wilson
bridge identity or observation test → prove near loss on raw predictions at
physical scale → obtain near contraction. In parallel prove
(9) on the same raw words → use (10) to subtract the full
zero-energy projection in the limit → density gives a gap.
On the observation route the first segment is controlled under
the hypotheses in [scalar.md](scalar.md). What remains is an
upper bound $\log(1/a)+O(1)$ on the cost of the rest of the
path on sufficiently many steps, with constants giving a uniform
physical contraction. The far recovery bound is independent.
Compare the near loss to the conditional variance on increasing
periods. A small far recovery alone passes a massless control.

**Earlier route via visibility.**

1. **Starting point.** Work in one reconstructed nontrivial
   phase with the forward cone and the compact-word bound
   (46.4) in the November manuscript. See [scope](sources.md).
2. **Established implication in these notes.** Removing zero
   energy by time differences gives $D(t)\le Ct^{-4}$.
   A relative prediction estimate $tV(t)\to\infty$ on dyadic
   physical times would force exponential decay by doubling,
   hence a gap by positivity and density.
3. **Missing arrow.** Bound the part of the evolved norm seen by
   the readings with weights chosen before taking large time.
   Relative precision matters. Neither a small fixed absolute
   error nor knowledge of a finite set of glueball correlators
   alone proves the estimate.
4. **Next discriminating experiment.** Use successively wider
   slabs, retaining a gauge-complete separator on small graphs
   as a reference. For a centred end observable $F$, measure
   the conditional mean $m_F=E[F\mid\text{middle}]$. For two
   reflected independent halves given the middle, the end
   correlation is exactly $E|m_F|^2$. Compare the loss
   $E|m_F-E[m_F\mid\text{retained readings}]|^2$ to this
   signal. Include the orientation test, the massless control
   and multiple translated words. Stop treating improved swap
   acceptance as progress if this ratio stays large. The
   denominator in the continuum criterion must still cover
   all channels.
5. **Full scope.** Require control through the physical limits
   for each compact simple group, together with the construction
   and observable-identification requirements. The $SU(2)$
   experiment is only a pilot.

The closest earlier work of ours is [two-copy surgery](https://github.com/nihilist-narwhal/ising-conformal-invariance/blob/906033924b6936d5e676f4538d176eba37c28051/ising-conformal-invariance/cloud/20261215/panorama/surgery.md),
[conditional prediction](https://github.com/nihilist-narwhal/ising-conformal-invariance/blob/906033924b6936d5e676f4538d176eba37c28051/ising-conformal-invariance/cloud/20261215/panorama/routing/noise.md)
and [the hidden checkerboard interaction](https://github.com/nihilist-narwhal/ising-conformal-invariance/blob/906033924b6936d5e676f4538d176eba37c28051/ising-conformal-invariance/cloud/20261215/panorama/routing/separator.md).
Huang's most relevant sections are 15, 16 and 32. This project
uses the algebra of sharing a cut across replicas. The Ising
parity-switching inequalities have not been imported into gauge theory.

## Reproduce

From the repository root, use Python 3. The recorded dependency
versions are in [requirements.txt](requirements.txt). To run every
finite check in a clean environment, use

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
for check in check_*.py; do
    python3 -B -W error "$check" || exit 1
done
```

The periodic estimates can be checked separately with
`python3 -B -W error check_periodic.py`. The E21–E24 JavaScript pilots
run separately under Node.js. These checks test calculations and examples. They do not certify
the proofs or the external assumptions. To run the separate seeded
cube experiment, use `python3 -B -W error cube.py --pairs 20000 --seed 3291`.
To regenerate the PDF, use `python3 -B make_proof_map.py` with the
system DejaVu fonts available under `/usr/share/fonts/truetype/dejavu/`.
