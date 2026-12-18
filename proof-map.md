# Yang–Mills existence and mass gap | proof map

[Visual map (PDF)](proof-map.pdf) · [Campaign status](README.md) · [Seven stress tests](walls.md) ·
[Source assessment](sources.md) · [Official problem, §§3–5](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)

**The full target is open.** For every compact simple gauge group
$G$, construct a nontrivial quantum Yang–Mills theory on $\mathbb R^4$
with the required axiomatic and physical properties, and in that
**same theory** prove a strictly positive, finite mass gap.
The gap may depend on the group and the physical unit.
The problem does not ask for its numerical value.

## 1. What a complete proof would contain

```mermaid
flowchart TD
    G["Fix an arbitrary compact simple G"] --> C["Construct and identify a nontrivial 4D Yang–Mills theory"]
    C --> H["Obtain the physical Hilbert space, vacuum and H"]
    H --> E["Prove any one equivalent gap criterion"]
    T["Three-time positivity on all finite word spans"] <--> E
    R["Uniform exponential decay on a total family"] <--> E
    Y["Positive jump sum with one common exponent"] <--> R
    P["Energy coercivity off the vacuum"] <--> E
    K["Fixed pin, uniform positive long-time loss"] <--> E
    CY["Uniform conditional replica cycles on a finite list of shapes"] --> BG["Unpinned block gap and separated-support contraction"]
    BR["End correlations after local boundary updates"] --> BG
    BG --> R
    U["Whole-box end overlaps or integrated two-copy loss"] --> K
    J["Observation cost along the fixed-pin path"] --> K
    Z["Conditional box gap above threshold at one physical size"] --> W
    W["Window gradient bound or raw link cost bound"] --> K
    N["Integrated observation bound on moving cuts"] --> L["Uniform near contraction"]
    L --> B{"Both bounds"}
    A["Strict bound on far recovery"] --> B
    B --> R
    V["Visibility with a suitable dense family"] --> R
    PP["Periodic purity ≥ 0.981 on one box at each cutoff"] --> LG["Uniform large-volume lattice gap at bounded physical stride"]
    AC["Averaged two-redraw cost below 1/4 by a fixed margin"] --> LG
    BC["Worst three-step bridge correlation below 1/2 by a fixed margin"] --> LG
    EV["Invariant space-time variance bound at scale β a²"] --> LG
    LG --> LT["Control the limits and identify the same vacuum and total family"]
    LT --> R
    E --> F["Existence and gap in the same theory for every G"]
```

The arrows from the research routes indicate sufficient inputs
with the accompanying hypotheses in §4. In particular the
moving-cut observation bound addresses only the near half of
route B1. The fixed-pin equivalence uses the additional grid
approximation hypotheses in route E below.

1. **Construct the theory.** Construct a relativistic theory
   directly or supply Euclidean data satisfying a valid
   reconstruction theorem with all its hypotheses. In the second
   approach verify the required covariance, positivity, regularity,
   symmetry and vacuum or phase properties. Reflection positivity
   alone is insufficient. The physical theory must satisfy
   axioms at least as strong as those cited by Jaffe and Witten.
   These include a positive Hilbert space, relativistic covariance,
   the spectrum condition, locality and a vacuum sector with the
   required uniqueness and cyclicity.
2. **Identify it as pure Yang–Mills for $G$.** Address the
   gauge-invariant local operators built from curvature and
   covariant derivatives, with the renormalization qualifications
   in §4 of the official description. Justify the required
   short-distance physics, including asymptotic freedom,
   perturbative matching, stress tensor and operator product
   behavior. Establish nontriviality. A generic massive field
   could pass every spectral test below.
3. **Prove the spectral assertion.** Normalize $H\Omega=0$ and
   show $0<m=\inf(\operatorname{spec}H\cap(0,\infty))<\infty$.
   Exhibit a nonzero positive-energy component. It ensures a
   finite upper bound on the spectral edge by spectral exhaustion.
   An isolated eigenvalue at $m$ is unnecessary.

For each equivalent test in §2, **existence and identification
as above, plus that test, for every required group** is a
reformulation of the full target. No gap test alone proves
existence. On a Wilson route the continuum and volume limits
and identification of physical observables must be justified.
A subsequential limit can serve if its properties are proved.
Mere compactness is explicitly excluded in the footnote on
[page 12](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=12).
Uniqueness of the vacuum in the chosen theory differs from
uniqueness across all possible constructions or subsequences.

## 2. Equivalent gap tests in a specified theory

Let $H\ge0$ be self-adjoint, $P_0=1_{\{0\}}(H)$ and
$Q=I-P_0\ne0$. Set $T=e^{-bH}$ for one fixed physical time
$b>0$. The spectral equations work even with multiple zero-energy
states. In a vacuum phase $P_0$ is the vacuum projection
under the usual unique translation-invariant vacuum assumption
and spectrum condition. Removing all zero-energy states in a mixture
does not establish that assumption. Let $\mathcal D$ be the
complex linear span of a total family of physical vectors.
“Total” means its span is dense. In a Euclidean construction
these can be vectors prepared by smeared gauge-invariant fields
and their finite products, provided totality is proved.

Fix $\Delta>0$ and $q=e^{-b\Delta}<1$. The following tests are
equivalent to $m\ge\Delta$.

| Test | Exact claim |
|---|---|
| Spectrum | $1_{(0,\Delta)}(H)=0$. |
| Energy inequality | $\lVert H^{1/2}v\rVert^2\ge\Delta\lVert Qv\rVert^2$ throughout the form domain. A form core suffices. |
| Bounded inverse | On $Q\mathcal H$, $H$ has a bounded inverse of norm at most $1/\Delta$. |
| One physical stride | $\lVert TQ\rVert\le q$. Equivalently $\lVert e^{-tH}Q\rVert\le e^{-t\Delta}$ for all $t\ge0$. |
| Euclidean decay | For each member $v$ of a total family, $\langle v,e^{-tH}v\rangle-\lVert P_0v\rVert^2\le A_v e^{-\Delta t}$ at sufficiently large times. Prefactors and starting times may depend on the member. The exponent is common. |
| Three-time inequality | For every $v\in\mathcal D$, the second drop in its raw Euclidean signal is at most $q$ times the first. See §3. |
| Relativistic mass support | With a Lorentz-invariant joint spectrum in the forward cone, every nonzero energy-momentum point obeys $E^2-\lVert \mathbf p\rVert^2\ge\Delta^2$. |

**Reasons.** The spectral theorem gives the first four rows.
If a positive-energy interval below $\Delta$ has positive projection,
some vector of a total family has positive spectral mass in
$(0,\Delta']$ for some $\Delta'<\Delta$. Its diagonal Euclidean
signal then decays at least as slowly as a positive multiple
of $e^{-\Delta't}$. The converse follows by integration.
Integer multiples of $b$ suffice. In the relativistic row,
boost a timelike point to rest. A nonzero null point can be
boosted to arbitrarily small positive energy. The reverse
implication uses $E\ge0$. The spectrum includes continuous parts.

**Two further formulations.** A positive gap exists exactly when
there is no sequence of unit vectors orthogonal to $\ker H$ with
form energy tending to zero. Equivalently there is a finite $K$ with
$$
 \int_0^\infty \langle Qv,e^{-tH}Qv\rangle\,dt
                      \le K\|Qv\|^2
$$
for every $v\in\mathcal D$. Integrate the scalar exponential
and use positivity. To pass from a dense span to all vectors,
first truncate the time integral, a bounded operator, and then
take the increasing limit. The optimal $K$ is $1/m$.
Finiteness for each probe separately is weaker.

## 3. A direct Euclidean target with three readings

At a positive distance from a reflection plane prepare a word
$F$ and its reflected conjugate. Translate the two apart by
total extra separation $t$. Reconstruction gives the raw
correlation $C_v(t)=\langle v,e^{-tH}v\rangle$. At $t=0$ the
two supports are still separated by the initial collar.
Coincident-point products are unnecessary.

Put $D_0=C_v(0)-C_v(b)$ and $D_1=C_v(b)-C_v(2b)$.
The target is one number $0<q<1$ such that
$$
                  D_1\le qD_0                               \tag{A}
$$
for **every finite linear combination** of the chosen words.
No vacuum expectation needs estimating. Indeed
$$
 qD_0-D_1=\langle v,(I-T)(qI-T)v\rangle.
$$
For energy $E$ the multiplier is
$(1-e^{-bE})(q-e^{-bE})$. It vanishes on the vacuum and is
strictly negative precisely for $0<E<-b^{-1}\log q$. By
boundedness and density the quadratic form is nonnegative
everywhere iff the forbidden spectral interval is empty.
Nontriviality of the positive sector requires $D_0>0$ for
at least one word. The best constant is
$$
           q_*=\sup_{D_0>0}D_1/D_0=e^{-bm}.
$$
This follows also by the density of $(I-T)^{1/2}\mathcal D$
in $Q\mathcal H$. The formula includes $q_*=1$ when $m=0$.

**Matrix version.** For each finite family let
$G_j=(\langle v_i,T^jv_k\rangle)_{ik}$, $j=0,1,2$.
Equation (A) is the single positive-semidefinite condition
$$
        q(G_0-G_1)-(G_1-G_2)\succeq0.                         \tag{B}
$$
For nested families with dense union of spans the optimal
finite constants increase to $q_*$. Each finite test gives
an **upper** bound on $m$, so a positive fitted mass on a
small family does not certify a gap. A proof needs one $q<1$
uniform in the family size. For a lattice implementation,
it suffices for every fixed finite family and the same $q$
to bound (B) below by $-o(1)I$ in the specified iterated
limits, assuming entrywise convergence to the claimed phase.
This does not demand a gap uniform over all lattice states.

**Why mixed readings matter.** Let two orthonormal excited vectors
$h,\ell$ have transfer factors $1/4,99/100$, respectively.
Take $v_\pm=h\pm\ell/10$. Each alone passes (A) with $q=1/2$,
since its drops are $0.7501$ and $0.187599$. Their difference
isolates $\ell$ and has drop ratio $0.99$. Now use orthogonal
$\ell_n$ with factors $1-1/(100n)$, the same $h$, and all pairs $h\pm\ell_n/10$. Add a vacuum vector.
The resulting family is total and every listed vector passes
the individual test at $q=1/2$, yet the spectral gap is zero.
This is a spectral counterexample, with no claim to be a gauge
theory. The diagonal decay test in §2 avoids cross terms by
requiring arbitrarily late times.

**A finite-time obstruction.** In [an exact spectral control](horizon.md)
a gapless channel and a gapped one agree at all integer times
through 25 if the vacuum weight is unknown. The first mixed
test rejecting the proposed gap uses time 26. Consecutive
ratios need time 42. The examples concern transfer data only.

**An exact scalar alternative.** In a separable physical space,
choose a total sequence $v_i$ and any positive weights with
$\sum w_i\|v_i\|^2<\infty$. Define
$$
 L_n=\sum_i w_i\langle v_i,T^n(I-T)v_i\rangle .
$$
Then $L_n>0$ and $L_{n+1}/L_n\uparrow e^{-bm}$, with equality
allowed between successive ratios. These are moments of a finite
positive measure on $[0,1]$ whose upper support edge is $e^{-bm}$
by totality. Cauchy–Schwarz gives log convexity, and the $n$th
roots tend to the upper support edge by testing neighborhoods
of that edge. Thus a ratio **limit** strictly below one is
equivalent to a gap. A long plateau at finite times can mislead.

## 4. Research paths and where they meet

The colors track the claims for the actual problem. The spectral
implications above are elementary theorems. Establishing their
hypotheses in continuum Yang–Mills is the outstanding work.

| Path | Estimate to prove | Logical role | Status |
|---|---|---|---|
| Construction | Check the candidate construction, group coverage, physical observables, short-distance identification, phase and reconstruction. | Shared requirement | 🟡 External input [under review](sources.md) |
| A. Direct | Prove (B) on every finite word span after the limits. | Equivalent gap test | 🔴 Open |
| B. Moving cuts | Bound the net loss over two consecutive moves as below. | Equivalent given the limit dictionary | 🔴 Open |
| B1. Split the losses | Show uniform near contraction and a strict bound on relative far recovery. | Sufficient for B | 🔴 Both physical bounds open |
| B2. Observation | Early control plus a remaining integrated cost bound on enough steps. | Sufficient for the near half of B1 | 🟡 Early SU(2) result depends on source estimates. 🔴 Remaining cost open |
| C. Visibility | Control translated overlaps relative to the whole propagated norm. | Sufficient for a fixed admissible family | 🔴 Open |
| D. Hamiltonian | Exclude unit vectors with arbitrarily low energy off the vacuum, for example by a coercive quadratic-form bound. | Equivalent gap test | 🔴 Open |
| E. Fixed pin | Bound the accumulated log loss of a time difference per unit physical time. | Equivalent under the witness and reconstruction hypotheses | 🟡 Reduction conditional. 🔴 Rate open |

### E. Hold the far boundary fixed

[The fixed-pin argument](fixed-pin.md) starts with a time
difference at antipodal cuts. Keep the pin fixed when moving
the other cut over each physical horizon. Take the two physical
limits before the large-time limit. Under the stated reconstruction
and bounded approximation hypotheses, the lower exponential
decay rate of the centered prediction variance is twice the
bottom energy seen by the word. A common positive rate for a
total family after filtering is equivalent to a positive gap.

This path bypasses the far estimate in B1. The extra input is
the availability of bounded witnesses on the far side of the
moving slice. Their individual bounds can diverge as the
approximation improves. The [remaining probabilistic estimate](fixed-pin.md#4-a-single-open-probabilistic-estimate)
concerns a single trajectory of successive predictions. Failure of the exact loss target
would produce [persistent predictions](fixed-pin.md#5-a-falsifiable-consequence-of-a-zero-gap)
on long physical windows.

#### E1. Test local randomness on a physical window

For SU(2), the [patch theorem](patch.md) bounds information
between microscopic regions and distant links. With the
bounded approximation input this excludes a prediction
readable on a few small separated patches. It gives no control
on a collective mode. A separate [window argument](window.md)
uses independent noise to make a nearly persistent prediction
readable to arbitrarily small multiples of $a^2$ in relative
mean square. To exclude such windows it would suffice to prove
either of the following.

* A restricted Poincaré bound with constant $K/(\beta a^2)$
  for the indicated additive functions.
* An upper bound $2\log(1/a)+O(1)$ on the integrated raw-link
  observation rate from weak to strong precision.

Both are open. The endpoint estimates alone do not bound the
gain between them.

#### E2. How could a persistent signal be read?

[Tests 1–2](walls.md) connect the strong measurement residual
to the spectrum of the **stochastic** link diffusion. This
operator is distinct from the physical transfer Hamiltonian.
A different SU(2) action with an embedded scalar passes both
endpoint checks with a closing gap.

* 🟢 [Tests 5–6](walls.md#6-arbitrarily-many-paths-through-narrow-sections)
  bound correlations for sums of paths crossing each designated
  section once. Overlap is allowed. For $l$ such sections of
  width at most $M$ links the bound vanishes when
  $l/((1+\beta)^2M)\to\infty$.
* 🟡 [Tests 3 and 7](walls.md#7a-different-scales-in-the-same-product)
  exclude two classes under the stated source and approximation
  assumptions. One consists of additive local polynomials of
  fixed range and degree. The other allows sums of products of
  a fixed number of plaquettes separated within each term by
  at least $a^{-b}$ lattice steps, $b>1/2$, for source exponent
  three. The classes are tested separately.
* 🔴 [Test 4](controls-gapless.md#3-hiding-the-sign) explains
  why collective decoding remains a concern. In a gapless
  comparison model the best additive local tests miss a mode
  that strings recover. Wide networks and increasing degree
  remain open.

#### E3. A pair through one boundary

[Keep the boundary shared](tensor.md) and decompose the free
curl response by its polynomial degree in the Gaussian field.
The first surviving color-invariant component is quadratic.
For a centered pair at separation $r$ and boundary distance
$R$ this gives $O(r^{-4}R^{-4}+R^{-8})$. The finite Wilson
estimate adds an explicit comparison error. It preserves these
powers over a small range growing with the coupling parameter.
The next target is the weaker $R^{-3}r^{-2}$ estimate of
[tensor.md (9)](tensor.md#4-how-much-extension-would-actually-suffice)
at $R=a^{-3/4+o(1)}$. That extension remains open. Together
with the other source and approximation inputs it would cover
all polynomial readings through degree nine.

#### E4. A joint test and the remaining relative orientation

* 🟢 [The gapless control](joint.md) is a free curvature field
  with local hidden orientations and erasures. It survives
  both raw-noise endpoint tests, singlet tensor contraction,
  and exact Gaussian screening across successive boundaries.
  Every fixed polynomial degree misses the persistent mode.
  A nonlinear decoder uses short detours and growing degree.
  This control tests selected properties of the route. It
  does not realize the Wilson action or the exact pin regression.
* 🟢 [The Wilson obstruction](rotations.md) applies to independent
  sections given the complement. Even with all relative labels
  revealed, one equivariantly selected rotation per section
  tends to Haar after composition if (2) there tends to zero.
  The estimate covers all representation indices.
* 🟢 [Two products](rotations.md#4-two-ordered-products-with-repeated-differences)
  also mix jointly when relative rotations differ sufficiently
  from the center in many sections, with the smoothing triples
  in (6). This holds with high probability for distinct parallel
  choices from bounded lists in every section, in fixed order.
* 🔴 The relative labels are still revealed. A pair differing
  only in its last section can transmit the last relative
  rotation exactly. A general argument must also control the
  information in the labels and supply a physical decay rate.

#### E5. What the relative labels contain

[Reconstruction and its entropy cost](relative.md) change the
interpretation of E4. At each spatial edge take the direct
route and its four length-three detours. Record only their
pairwise quaternion inner products. This uses square traces
and six-link traces only.

* 🟢 Across all three spatial directions, overlapping local
  frames recover the generic slice orbit up to three center
  winding signs. At a fixed pair of cuts the possible correction
  to screening has conditional rank at most seven.
* 🟢 For bounded invariant probes supported in a prefix of
  $k$ steps, the mean squared prediction loss from omitting the
  signs, averaged over $m$ successive remote cut positions, is
  at most $16\log(8)\|A\|_\infty^2 k/m$.
* 🟡 Under the fixed-pin assumptions with invariant bounded
  approximations, a pin chosen uniformly in the remote half of
  the forward semicircle and then held fixed gives the same
  spectral rate from just the short-loop arrays. At logarithmic
  running, sufficiently fine polynomial rounding suffices.
* 🔴 The resulting functions of the arrays can involve every
  site. The estimates give neither a microscopic step loss
  nor a common positive rate. A natural next test is to quantify
  how much precision this global decoder actually requires.

#### E6. Independent noise on the short traces

[Noisy block estimates and experiment](noise-loops.md) use a
single independent Gaussian error of standard deviation $\sigma$
per distinct trace. Write $r$ for a block radius in lattice steps.

* 🟢 For $r_0\le r\le\beta^\delta$ with some small $\delta>0$,
  the sign of the determinant of three local color vectors is
  recoverable with vanishing error exactly when
  $\beta^{3/2}\sigma/r^{3/2}\to0$. It becomes a fair guess when
  this ratio diverges. The upper and lower tests use the same readings.
* 🟢 At $\beta\sigma\to\infty$ even the whole array loses any
  bounded invariant observable on a fixed lattice patch.
* 🟡 Under E5's hypotheses sufficiently small polynomial noise
  on both cuts preserves the spectral rate.
* 🔴 At fixed noise, estimate the integrated squared posterior
  covariances with physical witnesses. A physical support can
  contain a diverging number of lattice sites.

#### E7. Choose the color frames after selecting the readings

[Scattered groups and the cost of matching them](sparse.md)
give a way to test E6 without aligning the whole lattice.

* 🟢 On the dyadic SU(2) Wilson torus, when $\beta\sigma\to\infty$,
  an exact Gaussian split leaves small scattered groups of requested
  traces. The labels include an exceptional-field test.
* 🟢 In a comparison model with independent isotropic link errors,
  each group can choose its own frame. Smooth backgrounds become
  invisible at fixed noise. A separate model hides a bit across
  distant groups even from every fixed-degree polynomial.
* 🔴 For Wilson, compare the two joint measurement laws tilted
  by opposite signs of a physical witness. Include selection costs
  and condition on earlier readings. Controlling one group at a
  time without that history would miss the dispersed bit.

#### E8. Can earlier answers change where the observer should look?

[Adaptive queries and fresh samples](adaptive.md) compare a
single SU(2) Wilson lattice to independent lattices answering
successive questions. The policy sees its own previous answers
and starts with private randomness independent of the field.

* 🟢 For fixed-size patches outside one another’s buffers and
  far from the target, replacing the first answer first bounds
  total variation by the number of queries times the largest
  single patch versus exterior TV distance. Even exact patch data
  are allowed. The available Wilson estimate gives a small power
  of the inverse coupling for the query budget.
* 🟡 Assume (2) in adaptive.md for every fixed smooth invariant
  stencil along one sequence with exponent three. For spacing
  $N^b$ up to fixed factors and subpower corrections on a spatial
  slice of side $N$, an entire packing of noisy queries then
  loses the exterior signal when $b>1/3$. For exact readings
  $b>1/2$ suffices.
* 🔴 The sparse requests from E7 have smaller spacings and their
  exceptional labels use the field. Combining separately safe
  transcripts in the same field still requires proof.

#### E9. One neighborhood and many successive shells

[Joint information in a block](blocks.md) allows nearby readings
in the history. It sums over all inner color-invariant tests.

* 🟢 In SU(2), for $k\ll R$, $R\le\lfloor\beta^{1/10}\rfloor/32$,
  a $k$-cube of raw links shares at most
  $C[(k/R)^8+R^4\log\beta/\lfloor\beta^{1/10}\rfloor]$ nats
  with the exterior of the concentric $4R$-cube under the
  hypotheses there. Nearby readings cost an additional
  $O(R^3/(\beta\sigma)^2)$. Charge a touching family once if it
  fits inside the inner cube.
* 🟢 In a massless three-color Gaussian curl model, the information
  from a dense noisy slice about a distant field is
  $O_\epsilon(N^{-5+\epsilon})$. The argument conditions on the
  actual earlier answers and uses successive shell contractions.
* 🔴 On Wilson, the information bound alone does not control
  maximal correlation. A sufficient test for dense invisibility
  is a product of conditional shell contractions decaying faster
  than $N^{-3/2}$ with the history exceptions controlled as in
  (7) there. A physical mass gap would require a further argument.

#### E10. Can curvature sustain a slow response?

* 🟢 [Two plaquette rotations](twist.md) force the gradient of
  any low stochastic mode to have mean squared covariant twist
  at least $c/\beta$ times its gradient energy. The estimate
  includes rare configurations. Even gradients of local loops
  can give negative action curvature on weak backgrounds.
* 🟢 [Resampling boxes](boxes.md) gives a sufficient finite
  volume test. A conditional Poincaré gap for every box exterior
  larger than $137.18\,\beta/R^2$ on side $R$ implies a positive
  stochastic gap on the scale $\beta/R^2$.
* 🟡 With E1 and its physical hypotheses, a weaker test on
  projected predictions at $R=B/a$ for one fixed $B$ would
  suffice. A zero physical gap forces an averaged response to
  box resampling at every fixed physical size.
* 🟢 [Two overlapping children](boxes.md#5-an-end-to-end-test-using-only-two-predictions)
  give a contraction if two end predictions have normalized
  overlap below $5/32$ at each of four cuts. Iteration needs
  a starting bound and a uniform margin at successive scales.
* 🔴 Neither box estimate at the required strength has been
  obtained for Wilson. The numerical calibration is scalar.

#### E11. Update a physical box in one move

* 🟢 [Whole-box resampling](redraw.md) removes the starting
  estimate in E10. For two close predictions on separated
  slices, a finite list of end tests must contain a high overlap.
  The proof uses conditional independence outside the one-plaquette
  neighborhood, with volume-independent constants.
* 🟢 [Two copies](redraw.md#6-a-two-copy-version-without-spectral-projection)
  express the alternative integrated test directly on a smoothed
  predictor. A single redraw before independent evolution changes
  the expected product of the final readings by a conditional variance.
* 🟡 Under the fixed-pin hypotheses a zero physical gap would force
  such persistent predictions. Bounds below $5/32$ by a uniform
  margin over sufficiently many fixed sizes would contradict them.
* 🟢 [One Wilson counterexample to a symmetry shortcut](anchor.md)
  at fixed size and weak coupling lets a shared exterior change
  the end overlap from below to above $5/32$ for the same singlet.
* 🔴 The averaged bound for the actual target remains open.
  The integrated version must control late update times.

#### E12. Three tests of the whole-box route

1. 🟢 [Disagreement](disagreement.md). Coupling the next update
   optimally still leaves a positive density of different
   gauge-invariant readings near a face in the stated SU(2)
   experiment. These distances vanish in physical units.
2. 🟢 [Color sensitivity](scramble.md). The mixed change caused
   by two distant redraws has a bounded truncated second spatial
   moment for a slow response. One may redraw an entire separated
   mask at small relative cost. This excludes dependence on
   certain thin remote color transports. A redundant reference
   across many regions is still possible.
3. 🟢 [Replica exchange and cycles](replica.md). Swapping only
   the two scalar predictions reduces the weighted rejection
   cost. Alternating end draws give a finite upper bound on
   maximal correlation via a normalized cycle integral.
   🟡 A uniform bound on a finite list would give an unpinned
   block gap and exponential decay on bounded words, implying
   the physical gap with the approximation and reconstruction
   inputs. 🔴 The uniform bound, including rare exteriors, is
   open. The weaker integrated swap test retains the E11 tail.

#### E13. Can exceptional exteriors defeat E12?

* 🟢 [Tuned corner](corner.md). A specified SU(2) exterior forces
  correlation approaching one for $n^5\log\beta=o(\beta)$.
  The added color direction is an exact random walk conditional
  on the other data. At logarithmic running it loses memory
  across a fixed physical buffer. The remaining channel is open.
* 🟢 [Adding a collar](collar.md) allows exceptions with small
  conditional probabilities under local redraws. This covers
  a neighborhood of the tuned family even if a test is
  concentrated on those exteriors. Two distant patches give
  an additional gain from E12.
* 🟡 [Sweeping the exterior](collar.md#5-a-broader-test-using-a-sweep-of-the-entire-boundary)
  gives an alternative to the original uniform requirement.
  A uniform bound strictly below $5/32$ on expected end
  correlation after a prescribed schedule would suffice under
  the stated budget, physical limits and E12 assumptions.
* 🔴 Control of the post-update average from arbitrary starting
  data remains open. Small unconditional probabilities alone
  do not resolve it.

#### E14. Does a collective signal need a common color direction?

* 🟢 [Surface test](surface.md). After a sparse exterior refresh,
  sitewise rotations with nonzero imaginary parts on the faces
  must pay a quantitative field mismatch with high probability.
  Ordinary SU(2) exteriors still transmit a scalar signal above
  the E13 threshold when weak coupling is taken first at fixed
  lattice size. Every symmetric split fails the common-bound
  test in this order of limits.
* 🟡 [Exit criterion](escape.md). It suffices to bound the exit
  probability of every exterior event with high mean correlation
  from below by a constant times the inverse size ratio to a
  power strictly below 3/2, with one surface sweep and the E12
  assumptions. Some poor starting states can persist.
* 🔴 First bound the equilibrium mean on the physical trajectory.
  If this fails, even the whole space defeats the exit criterion.
  If it passes, look for a persistent subevent. A successful
  inference about the gap still requires continuum reconstruction.

#### E15. Does an interaction shorten the memory of size?

* 🟢 [One-site transfer](valley.md). For fixed interacting SU(2)
  loops without isolated vertices, alignment suppresses transverse
  motion. In the sector invariant under each center flip, the
  optimal correlation time scales as $\beta^{1/3}$ instead of
  the free size reading's order $\beta$. Winding signs give
  far slower channels if admitted. This connects E14 to the
  Hamiltonian approach D in a reduced system only.
* 🟢 [Static spatial test](holonomy.md). In a specified transverse
  Gaussian system the nonconstant modes lower the free-energy
  cost of a half-turn in adjoint holonomy at large side $L$.
  The total stays positive and scales as $1/L$.
* 🔴 Control the normalized transfer across many interacting
  spatial cells. Neither the homogeneous ansatz nor the static
  cost establishes a volume-independent rate or E14's criterion.

#### E16. Which delays matter for a physical reading?

* 🟢 [Dynamic background](response.md). At one loop in background
  Feynman gauge the time-dependent coupling of the vector components
  reverses the kinetic sign relative to two scalar waves. At lags of
  two or more the quadratic action has positive coefficients.
* 🟢 [Physical sign and positive sum](memory.md). A physical inverse
  slice covariance has nonpositive coefficients away from time zero.
  Their negatives define jump weights. No finite-range correction
  can reconcile the two tails. 🟡 A common exponential tilt passing
  the jump test on a total family is equivalent to a positive gap
  in a reconstructed vacuum sector.
* 🟢 [Delayed size response](delayed.md). On one SU(2) site,
  a positive fraction of a tilted jump sum comes from delays
  at least a fixed fraction of the inverse even-sector gap.
  The proof uses the presence of multiple excitation energies.
* 🔴 Bound the entire tail in a spatially extended physical model.
  Passing the test on finitely many lags is insufficient.

#### E17. Can the loop sizes alone see every slow signal?

* 🟢 [Hidden partner](partner.md). Inverting one loop at every
  time preserves the one-site law and every size reading while
  reversing a signed relative trace. For equal all-pair interactions,
  the weak-coupling oscillator mixes loop labels orthogonally.
  The size imbalance and the signed reading therefore have the
  same limiting normalized autocorrelation on the rescaled time axis.
* 🔴 An extended spatial plaquette generally breaks this inversion.
  Test which relative signals survive between cells. Exact spatial
  reconstruction in E5 gives no estimate on the temporal decay.

#### E18. Does local error correction force a topological signal?

* 🟢 [Local operations](cleaning.md). On a finite SU(2) spatial
  torus, an operator commuting with all the specified errors
  is a linear combination of eight flat center twists. The sum
  of commutator defects over a bounded number of dispersed
  layers controls the operator-norm distance to that algebra.
* 🟢 [Erasure on a low transfer band](finite-code.md). Apply the
  link rotations and then random phases of the E5 short traces.
  With polynomial trace resolution, all that survives up to
  the stated error is a measurement of center flux, even for
  inputs entangled with a reference.
* 🟢 [Gapless stress test](softcode.md). In free Maxwell theory
  a soft pair passes the approximate local Knill–Laflamme test
  even for extensive arrays of separated balls. A connected
  detector on the scale of one wavelength sees it.
* 🔴 The error layers can inject high energy. No implication
  from long physical lifetime to survival of those layers has
  been proved.
* 🟢 [A surviving classical bit](surviving-bit.md). A slow
  transfer vector and the vacuum encode a bit that remains
  distinguishable under every update preserving the stationary
  pair law with an untouched neighboring slice. This includes
  vectors concentrated on rare configurations.
* 🟡 For these errors a uniform output distance below $2/\pi$
  on all the binary tests gives contraction at the chosen stride,
  with reconstruction and totality needed for the physical gap.
  🔴 The erasing rotations fail the pair constraint. A replacement
  with a sufficient contraction estimate remains open.

#### E19. Can two independent slices share the same neighbor?

* 🟢 [Exact test](coupling.md). Prescribe the two stationary neighbor
  pairs and independent endpoints. A feasible triple erases all
  classical slice signals and bounds the centered transfer norm by
  $1/\sqrt{2}$. For a single event there is an exact cut formula.
  Short strides can fail even in gapped Gaussian models.
* 🟢 [Electric limit](midpoint.md). On any finite SU(2) graph,
  with no spatial magnetic weight, a spherical construction succeeds
  at a stride asymptotic to $0.32373\beta$ lattice steps.
* 🟢 [Wilson interaction](magnetic.md). One lattice step suffices
  for a continuous single square at $(\beta,\beta_s)=(8,8)$ and
  $(10,2/5)$, and for two adjacent squares at $\beta=8/5$ with
  any finite nonnegative magnetic coupling.
* 🔴 The interacting estimates do not yet extend uniformly to large
  overlapping graphs at weak bare coupling. Products only cover
  independent copies. 🟡 A uniform physical stride bound would yield
  the gap estimate subject to the construction and limit requirements.

#### E20–E24. What would one good periodic box buy?

* 🟢 [Common neighbor](E20-common-neighbor.md) extends to arbitrary
  finite volumes at strong coupling and in a weak magnetic range.
* 🟡 [Periodic bootstrap](E21-pairing.md). For even $s\ge16$, purity
  at least $0.981$ on $s\times(2s)^3$ suffices for lattice gap
  $\ge 1/s$ on larger spatial rectangles at that coupling under the
  stated transfer hypotheses. [Sources](E21-reading.md).
* 🟢 [Detector comparison](E24-detector-tail.md). A projection error
  controls missed pairing information. [Pilot results](E22-E24-overview.md)
  cover free boundaries or truncated examples.

#### E25–E28. How small a box is ruled out?

* 🟢 [Fixed periodic box](E25-periodic.md). The purity falls like
  $\beta^{-3/2}/\log\beta$. A center-invariant winding trace retains
  pairing information down to a calculable precision.
* 🟢 [Interacting barrier](E26-barrier.md). On spatial cubes with
  $\beta\ge A L^{16}$ the top levels in all eight SU(2) electric
  sectors are exponentially close in $\sqrt{\beta/L^3}$.
* 🟢 [Fixed-side count](E27-count.md) and [growing cubes](E28-neutral.md).
  Even in the neutral sector, many levels approach the ground.
  Purity tends to zero for $s=O(L)$ in the same regime.
* 🔴 At the physically relevant larger lengths, bound the full
  thermal trace relative to its largest eigenvalue. The extensive
  errors in the local quadratic comparison overwhelm the holonomy
  cost there. The construction and continuum passage are also open.

#### E29–E33. Where can a volume factor cancel?

* 🟢 [Independent review](E29-E32-review.md) and [gauge curvature](E29-ward.md).
  Invariant functions have a mandatory Hessian cost on simple graphs.
  [E30](E30-transfer.md) converts a space-time variance estimate to
  a physical transfer bound. It gives an explicit strong-coupling
  result. The needed weak-coupling estimate remains open.
* 🟡 [Bridge test](E31-bridge.md). Maximal correlation below $1/2$
  by a uniform margin between the two interiors of a three-stride
  bridge would suffice. A rare corridor defeats this worst-case test.
* 🟡 [Averaged criterion](E32-average.md). Instead bound $c_2$
  strictly below $1/4$ at a stride bounded in physical units.
  Both criteria need the relevant spatial volumes. They do not
  inherit E21's enlargement argument.
* 🟢 [Midpoint identity](E33-midpoint.md). A signed quadratic form
  measures the difference from the threshold. The averaged test
  tensorizes and passes the exact corridor control. 🔴 Prove a
  uniform positive difference relative to conditional variance
  on the interacting SU(2) lattice.

#### E34–E37. How far can curvature take us?

* 🟢 [E34](E34-sharp.md) proves the sharp bound
  $-d I\le\nabla^2 S\le d I$ for SU(2), with an extension to unitary
  representations. [E35](E35-transfer.md) gives a physical lattice
  gap for compact connected simple groups at strong coupling,
  including four-dimensional SU(2) for $0<\beta<3/16$.
* 🟢 [E36](E36-vacuum.md) shows why a uniform positive lower bound
  on one-sided vacuum curvature cannot supply the missing estimate.
  A regular SU(2) orbit defeats every stride on sufficiently large
  even spatial tori at $\beta>13/25$. This only blocks the pointwise
  argument, leaving conditional variance estimates open.
* 🟢 [E37](E37-seven-eighths.md) proves the E32 test recovers at
  least $7/8$ of the true gap in the free-cube Gaussian singlet
  limit, sharply at fixed stride as the cube grows. 🔴 Control
  the averaged midpoint error when interactions persist at
  physical scales. The control's own gap vanishes as its side grows.

#### E38–E40. Can conditional redraws recover the full gap?

* 🟢 [E38](E38-redraw.md) cancels the leading quadratic error
  with four redraws. The Gaussian singlet mass ratio tends to
  one in the same ordered limits as E37.
* 🟢 [E39](E39-diffusion.md) proves small-step recovery for
  every fixed smooth compact diffusion, including its compact
  symmetry quotient. Two redraws can fail even on a smooth circle.
* 🟢 [E40](E40-bottleneck.md) shows that an increasingly rare
  middle state forces the degree of these monotone polynomial
  tests to diverge, even on three states.
* 🟡 A uniform bound below one half on the new quotient at bounded
  physical stride would imply a positive physical gap under the
  transfer and continuum hypotheses. 🔴 Control the averaged error
  on interacting Wilson lattices as cutoff and volume change.

#### E41. Which topological barriers matter?

* 🟢 [Time reversal and the rotor](E41-rotor.md). The full Euclidean
  Poincaré constant can be exponentially small while the symmetric
  additive class in E30 still recovers the leading physical mass.
* 🟡 For E35's Wilson normalization, a symmetric pair Poincaré
  constant $\lambda_+$ gives $m\ge\log(1+\lambda_+/(\ell\beta))$
  in lattice units. 🔴 Prove the required scale
  $\lambda_+\gtrsim\ell\beta a$ on the interacting vacuum pair law.

#### E42–E43. Does refining time remove false barriers?

* 🟢 [E42](E42-barriers.md) proves the fixed-step double-well
  obstruction. Even with arbitrarily fine Wilson time steps, a
  relative link near a secondary center peak defeats E41 for
  defining SU($N$) with $N\ge5$.
* 🟢 [E43](E43-refresh.md) adds one conditional variance. The
  resulting bound recovers the leading Hamiltonian gap for the
  compact group kernels of E42 on a fixed graph. The original
  pair constant suffices for circle and SU(2) Wilson steps.
* 🟡 With $B=\ell\beta_t$, the estimate
  $\Lambda_\alpha\gtrsim Ba$ for $0\le\alpha\le2B$ would give
  the physical transfer bound. 🔴 Control the spatial vacuum gap
  and conditional score covariance in E43 (4), or bound the
  combined form directly, uniformly along the interacting limit.

#### E44–E46. Can a low state hide in high-action blocks?

* 🟢 [Uniform flux](E44-flux.md) forces the vacuum score to vanish
  even when a block's boundary gradient is large. This obstructs
  the proposed pointwise drift on ordinary cubes.
* 🟢 [Block marginal](E45-block.md). Averaging the exterior gives
  a drift for the marginal. An exponential weight controls bad
  clusters for every low-band state of the SU(2) Hamiltonian.
* 🟢 [Direct Wilson bound](E46-wilson-block.md). Transfer positivity
  and a product trial bound clusters on one slice without a
  continuous-time approximation. The probability bounds are
  uniform in the exterior volume at the stated thresholds.
* 🔴 Control motion among low-action configurations. Distinct slow
  states may all put negligible mass on high-action clusters.

#### E47–E48. Can the twisted ratio improve at every doubling?

This side test uses two orthogonal half-turns in the two-dimensional
O(3) spin model at zero topological angle.

* 🟢 [Normalized gluing](E47-klein.md) factors the change of the
  square into a rectangular twist ratio and two sector purities.
  Subsampling the four parity classes proves $r_{2L}/r_L\to0$
  at each fixed $L\ge2$ as $\beta\to\infty$.
* 🟢 [Periodic loop expansion](E48-loops.md) proves
  $1-r_{2L}<(1-r_L)/2$ for every $L\ge2$ at $0<\beta\le1/2$.
* 🔵 Continuous-spin samples suggest a sign change between
  $\beta=1.7$ and $1.8$ for the first doubling. Exact integration
  bounds two of the previously reported $2\times2$ entries away
  from their quoted values.
* 🔴 Find a coupling-dependent starting scale or control the
  fluctuation term after subtracting the classical energy drift.
  A link to a physical mass gap would itself require proof.

#### E49–E51. Does the gain distinguish a gap?

* 🟢 [Controls](E49-countermodels.md). Gapless XY has positive
  corrected gain for $8\to16$ at sufficiently large $\beta$.
  The sign alone fails. Neon corrected the two E48 table entries
  in a follow-up and attributed the mismatch to mixed quadratures.
* 🟢 [Helicity](E50-helicity.md). The O(3) stiffness loss exceeds
  $1/15$ in the limit $\beta\to\infty$ at each fixed size. In
  this order of limits the subsequent large-size loss approaches
  $\log 2/(3\pi)$, whereas for XY it vanishes.
* 🔴 Prove a lower margin while the running stiffness is large,
  uniformly in size. The two replica terms have competing signs.
* 🟡 [Transfer bound](E51-spin.md). Exponentially small periodic
  stiffness implies exponential spin decay in the periodic limit.
  For a raw Klein deficit the conclusion concerns a transverse-twist
  limit and the transfer direction. E51 (2) specifies a sufficient
  accumulated bound. The singlet sector is separate.
* 🟢 [Correction floor](E51-spin.md#3-the-corrected-deficit-necessarily-has-a-polynomial-floor).
  The corrected deficit cannot decay exponentially, even at high
  temperature. Revert to the raw observable for the last step.

#### E52–E53. Can the rotor pay for widening?

* 🟢 [Rotor comparison](E52-rotor.md). At matched initial mean
  a nondecreasing concave profile has at least the linear rotor
  loss. The rotor loss exceeds $1/9$ for initial $Y\ge.15$.
* 🟡 For the actual transfer, E52 (4) gives the parallel contribution
  $B>1/18-(\epsilon_1+2\epsilon_2)/6$ under the stated weighted
  sector comparisons. These are sufficient conditions.
* 🟢 [Strip counterexample](E53-strips.md). Purity increases from
  spin 6 to 7 on the $8\times4$ rectangle at small positive coupling.
  A blanket monotonicity argument fails.
* 🔵 On a width-4 strip the thermal slopes can fail concavity
  while a comparison profile still works through spin 4.
* 🟢 Widening first costs less than $.018$ in the fixed-size
  $\beta\to\infty$ limit. Reversing the order changes the split.
* 🔴 Bound the weighted sector costs and adverse widening term
  uniformly while stiffness is large. The E51 infrared step is separate.

#### E54–E55. Which terms actually need control?

* 🟢 [Normalized spectral fold](E54-winding.md). The multiplier
  $(p_i+p_j)/P$ can be less than one. The antipodal correlator
  includes unequal-energy transitions.
* 🟢 [Loop comparison](E54-winding.md). Row terms differ at order
  $\beta^{L+2}$ for $L\ge3$, yet the width gain starts negative
  at order $\beta^{2L}$. For all sizes and $0<\beta\le1/2$,
  $B_1=-A<.047$. This is already in the E51 disordered regime.
* 🟢 [Charge traces](E55-columns.md). Integrating the twist and
  column rotations gives a bounded estimator for each charge
  and an explicit tail estimate without assumptions on the
  higher spins.
* 🟡 E55 (4) gives a sufficient comparison using a finite prefix
  of exact charges. 🔵 Measured inputs through width 16 keep the
  expression positive. They do not certify the premise.
* 🔴 Control simultaneous winding beyond the series regime and
  the weighted low-spin violations in the same range of coupling.

#### E56–E58. What remains after matching total winding parity?

* 🟢 [Switching](E56-switch.md) gives the exact normalized
  covariance. The ratio on a connected graph at $W_x=1$ can
  reach $(695/681)^m$ for any positive integer $m$. Net winding
  zero also fails to guarantee unchanged lifts.
* 🟢 [Parity](E57-parity.md) gives $B_1=S_1+S_2$. The matched
  term $S_1$ is negative at both temperature extremes at fixed
  size and at every positive coupling for $L=2$. The stronger
  ordering by individual charge fails at low temperature.
* 🔵 Measured $Y_+-Y_-$ stays positive through size 16. The sign
  of $S_2$ at $L=16,\beta=2$ is unresolved on replication.
* 🟢 [Residual](E58-residual.md) starts at $h^Lt^{2L}$ with
  strictly negative coefficient. At fixed size its isotropic
  low-temperature limit is strictly positive and below .018.
* 🟡 A uniform $S_1\le0$ and $S_2\le\epsilon<1/18$ would
  limit the adverse width gain. The E52 lengthening estimate
  would still need a larger certified loss at the same scales.
* 🔴 Bound the positive curvature contribution across the
  crossover after summing sectors. This is a planar O(3)
  comparison route. The four-dimensional construction and
  gap remain separate obligations.

#### E59. Can we bypass the parity sign?

* 🟢 [Aligned charge tails](E59-aligned.md). For a second moment
  one rescaled charge replaces two independent replicas exactly.
  After equal Gaussian smoothing, the integrated positive tail
  difference bounds $B_1$ directly or $S_2$ with a sign mixture.
  In the fixed-size cold limit the independent comparison costs
  order $\beta$ while the aligned one costs less than .054.
* 🔵 At $L=16,\beta=2$ the longer repeat estimates the direct
  upper bound at $.0146\pm.0017$. This is a sampled functional.
* 🟡 A uniform upper bound below the certified parallel loss
  would suffice for the width step, with no parity sign assumption.
* 🔴 Obtain a common bound through the crossover. The fixed-size
  expansion gives no uniform control of the remainder.

#### E60–E61. Which geometry and what to match?

* 🟢 [Stop-loss](E60-tall.md) integrates the tail difference once
  before taking positive parts. At $W=H/2$ its cold limit is
  below .050 for each fixed even $H\ge8$.
* 🟡 For the same aspect, E55 allows $1/9$ before sector errors
  if $Y(H,H)\ge.15$. Control both errors and the stop-loss
  integral in the same running regime.
* 🔵 The E55 margin after stop-loss subtraction favors tall
  rectangles at $H=8,16$ in the sample. The ordering changes
  when using the directly measured parallel loss.
* 🟢 [Magnetization length](E61-magnet.md) explains opposing
  directional terms that cancel exactly in the trace. Matching
  lengths can introduce a positive first-order error.
* 🔴 The conditional XY moment bound controls one tail. A
  comparison must preserve cancellation between both geometries.

### B. Compare successive net losses directly

In [bridge.md §5](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm)
the reflected signal is $h(x)=C_v(2x)$, because the word and
its reflection move apart symmetrically. Use cut stride $b/2$
and repeat the same two-cut move starting at $x=0$ and $x=b/2$.
Write $N_j$ for near loss and $A_j$ for far recovery on move
$j=0,1$. On each periodic lattice (8) identifies their difference
with the drop between antipodal norms. Thus for the same phase,
word and limiting prescription as in (A),
$$
 D_j=\lim (N_j-A_j),\qquad
 \lim\big[(N_1-A_1)-q(N_0-A_0)\big]\le0.                    \tag{C}
$$
The inequality is the **target**, not an estimate already proved.
Only the combined quantities need limits. This permits cancellation
between changes at both cuts. It may avoid demanding two
independent inequalities or a Poincaré bound on rare configurations.
The new wording alone gives no dynamics. If the limits describe
a mixture, one must justify passage to a qualifying phase and
the associated dense family before claiming the prize result.

### B1 and B2. The probabilistic sufficient route

The [near/far argument](bridge.md) instead asks for a retained
near fraction $\rho<1$ and far recovery at most $\theta<1$
times the near loss. Its conclusion contracts the vacuum-subtracted
signal per cut stride $b/2$ by $1-(1-\theta)(1-\rho)$, giving
a physical gap of at least
$-b^{-1}\log[1-(1-\theta)(1-\rho)]$. Here it suffices to work
on a total family of individual words at arbitrarily late times
with common constants.

For the near bound, [Gaussian observation](observation.md)
cancels the interslice coupling at its endpoint. Our
[conditional early result](nested.md) goes up to unscaled
precision $a^{3/4+\epsilon}$ in a periodic SU(2) trajectory.
It uses [ultraviolet hypotheses](scalar.md), at fixed period
first, with exceptional pins negligible for the specified words.
What remains is to control the [integrated rate](flow.md)
on the rest of the interval by $\log(1/a)+O(1)$ on a positive
fraction of steps, with constants giving physical contraction
as the period grows. This bound is sufficient. A limiting
average of $4/3$ alone lacks the required error control.
The far estimate remains separate.

### C. Translated observations

[Visibility](visibility.md) gives a doubling argument for a
weighted positive-energy heat signal $D(t)$. With its polynomial
input $D(t)\le Ct^{-4}$, a bound
$D(2t)\le Kt^{4-\epsilon}D(t)^2$ at large dyadic times suffices.
The translated-probe version $tV(t)\to\infty$ also suffices.
For a prescribed family it can be stronger than a gap. Section 5
of that note explains the different quantifier involving existence
of a suitable family. One can construct such a family using a
known gap, which does not prove it.

## 5. Tests that can mislead

* A fixed set of apparently massive glueball channels can miss a
  lighter sector. A gauge-dependent propagator can test the wrong
  Hilbert space entirely.
* Clustering without a rate, power-law decay, or arbitrarily small
  low-energy spectral weight can coexist with positive spectrum
  accumulating at zero. Exponential decay in Euclidean time for
  a total family at a **common rate** is the precise test here.
* A positive finite-box gap can come from the box walls.
  [Our open-box calculation](open-box.md) is a control.
  Strong-coupling results at fixed lattice spacing do not
  establish a physical continuum gap.
* The official discussion lists confinement and an isolated
  one-particle state as further problems. Neither a claimed
  Wilson-loop area law nor numerical glueball spectroscopy is
  by itself an equivalent formulation.
* An SU(2) proof would still need the remaining groups. No common
  gap constant across different groups is demanded.
