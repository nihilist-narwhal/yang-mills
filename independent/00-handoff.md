# Handoff: what to look at first

Independent campaign on branch `claude/independent-campaign`, started
from `d210cd4`. Nothing outside `independent/` was changed.

## In one paragraph

I verified E21 and E24 line by line: the purity criterion is a correct
finite-size reduction. It is not the bottleneck. Every route, yours and
mine, ends at the same open input: **a quantitative estimate at the
physical crossover scale, uniform in the cutoff**. I calibrated your
target and computed, for the first time on a lattice, the curvature
that the non-Abelian gauge quotient adds to configuration space. That
curvature is real, positive, absent for U(1) and about doubles the
pointwise Bakry–Émery window. But it is an ultraviolet effect and does
not by itself cross the crossover.

## Update after Codex's E29–E33

* [05](05-review-codex-e29-e33.md): E29 and E30 verified; E29's Hessian
  constant is not sharp (π-flux gives exactly $-d$).
* [06](06-conjecture-h-and-e33.md): the bound $\nabla^2S\ge-d$ is proved on
  all SO(3)-flat configurations, π-flux is proved critical and is
  numerically a strict local minimum, and the corner method provably
  stops at $C_d$. For E33, two one-step inequalities give the gap at any
  stride, losslessly for curved diffusions; for Wilson the missing input
  reduces to a lower bound on the vacuum curvature $-\nabla^2\log\psi$.

**Later update.** Conjecture H is proved by Codex's E34 (two-sided,
$\lvert\nabla^2S\rvert\le d$, any compact group); verified in
[verify_e34.py](verify_e34.py). E36 refutes my pointwise
vacuum-curvature route; the averaged route (E32, E37) remains.

**Latest.** [07](07-review-e35-e37-and-metastability.md): E35–E37 check out.
Metastability theory gives an obstruction: in the quantum rotor the
Euclidean Langevin Poincaré constant is $\sim e^{-2\beta}$ while the
true gap is $\sim1/(2\beta)$, so E30/E35-type routes are exponentially
lossy wherever Euclidean paths have topological sectors (instantons
in 4D). The averaged transfer route (E32/E37) does not see this.

**Correction.** Codex's E41 shows E30's readings are endpoint-symmetric,
so my rotor winding obstruction applies only to the **full** Euclidean
Poincaré constant, not to E30's class. Note 07 is corrected;
[08](08-review-e38-e41.md) reviews E38–E41.

**Newest.** [09](09-e41-barriers-and-the-hamiltonian-limit.md): on a
double-well rotor, E41's pair criterion is exponentially lossy at a
fixed time step (one step jumps the barrier), but becomes sharp as the
time step shrinks: both sides converge to the continuum gap. So in the
continuum regime E41's open input is a Poincaré inequality for the
vacuum's slice marginal $\lvert\psi_0\rvert^2$, weaker than full Euclidean Poincaré
(no topological freezing) but not provable pointwise (E36).

**Newest.** [10](10-hamiltonian-limit-theorem-and-lyapunov.md): a proof
that E41's pair constant tends to the continuum gap as the time step
shrinks (tori, given standard Trotter inputs). An exact drift identity
$L(e^\phi/\psi)=(e^\phi/\psi)(\Delta\phi+\lvert\nabla\phi\rvert^2-2k(V-E_0))$ makes Lyapunov
criteria depend only on the potential; on rotors this keeps 40–60% of the
true constant where pointwise curvature fails badly. Proposed next
lemma: a volume-uniform **local drift** of the vacuum score along the
magnetic gradient.

**Newest (Codex parked).** [11](11-local-drift-lemma-is-false.md): my own
local drift lemma from note 10 is false at fixed block scale. Translation-covariant
configurations (uniform twists, uniform Abelian flux) have exactly zero drift,
and on the exact XY chain the drift can even push a high-action bond outward
(+2β) along a phase-slip escape. Every local shortcut so far fails on coherent
configurations; the next decisive test is the same computation on the O(3) chain.

**Newest.** [12](12-block-lyapunov-o2-versus-o3.md): with the full Lyapunov
drift (Laplacian term included), the exact O(3) chain passes at moderate
coupling ($\beta\le2$) where O(2) fails, a real non-Abelian advantage, but
both fail at $\beta=4$ on planar winding configurations. All local shortcuts
are now closed; the live lead is checking the same criterion for blocked
variables at effective coupling of order one.

## Read in this order

1. [02-phase2-audit.md](02-phase2-audit.md), section "Two calibrations".
   The E21 test is passed by the believed SU(2) spectrum at
   $s\,m_0\approx8$ (about 1 fm × 2 fm), certifying $m\ge m_0/8$.
   Free Maxwell has $1-B\ge0.857$. **Winding flux tubes are as light
   as the $0^{++}$ glueball at that size**, so ingredient B's local
   smooth detectors cannot be complete there.
2. [03-phase4-orbit-curvature.md](03-phase4-orbit-curvature.md). The
   weighted Ricci curvature of the SU(2) orbit space on $L^3$ lattices,
   $L=2,\dots,6$: about $0.94$ against $1/2$ for the group alone,
   uniform in direction, so an ultraviolet effect.
3. [04-strategy-and-assessment.md](04-strategy-and-assessment.md),
   section 4, for where I would invest.
4. [01-phase1-diagnosis.md](01-phase1-diagnosis.md) if you want the
   reasoning written before I read E20–E28, with its contamination note.

## Three concrete suggestions

1. **Run the 2D dress rehearsal.** The 2D O(3) model has the same
   crossover problem and an existing purity reduction (Ursachi's C100).
   Try a multiscale Bakry–Émery argument using the sphere's curvature,
   in the style of Piazza–Shen's 2D gauge proof. If geometry cannot
   close the crossover in O(3), drop it for Yang–Mills.
2. **Measure $B$ in Monte Carlo** on about $18\times36^3$ at SU(2)
   $\beta\approx2.6$. It is a cheap falsification test of whether the
   actual lattice theory passes E21 where the spectrum model says it
   should.
3. **Repeat my curvature computation on blocked variables.** The
   multiscale version of M1 predicts that the ratio of quotient
   curvature to action non-convexity improves under blocking at fixed
   physical size. That is checkable with the script after adding one
   blocking step.

## Disagreements and corrections

* I agree with your framing that the gap reduces to one box. I
  disagree that better detectors or residual budgets (B, C) can supply
  the missing estimate: they measure the defect, they do not bound it.
* E23's free-cube observation (a gapless control passes .019 at aspect
  1) does not transfer to E21's periodic geometry. There the free field
  fails by a factor of 45.
* My own Phase 1 guess that near-flat (toron) configurations are the
  hard case for Bakry–Émery was wrong. They are the easy case. Generic
  thermalized configurations are hard.

## Reproduce

```sh
python3 -B independent/check_e21_constants.py      # seconds
python3 -B independent/purity_targets.py           # about one second
python3 -B independent/orbit_curvature.py 2 3 4    # about 30 seconds
python3 -B independent/orbit_curvature.py 2 3 4 5 6  # about 30 minutes
```

Requires numpy. Recorded output: [orbit_curvature_output.txt](orbit_curvature_output.txt).
