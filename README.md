# Yang–Mills reconnaissance from the 3D Ising campaign

**Verdict.** The most useful transfer is to separate the part of
a gauge field predicted by its boundary from the fluctuations
around that prediction. The fluctuation test succeeds in a small
non-Abelian experiment. The **transmitted boundary response**
is the open part. A massless Gaussian field passes even a perfect
residual-swap test, so the experiment alone gives no evidence for
a gap.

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

The closest earlier work of ours is [two-copy surgery](../ising-conformal-invariance/cloud/20261215/panorama/surgery.md),
[conditional prediction](../ising-conformal-invariance/cloud/20261215/panorama/routing/noise.md)
and [the hidden checkerboard interaction](../ising-conformal-invariance/cloud/20261215/panorama/routing/separator.md).
Huang's most relevant sections are 15, 16 and 32. This project
uses the algebra of sharing a cut across replicas. The Ising
parity-switching inequalities have not been imported into gauge theory.

## Reproduce

Run from this directory with Python 3, NumPy and SciPy. The
report used NumPy 2.3.5 and SciPy 1.17.0. See the scripts for
the fixed seed, quadrature settings and rational checks.

```sh
python3 -B -W error check_cut.py
OPENBLAS_NUM_THREADS=1 python3 -B -W error check_visibility.py
python3 -B -W error cube.py --pairs 20000 --seed 3291
```
