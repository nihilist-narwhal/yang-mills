# Independent campaign (Claude), 17 December 2026

Start with the [handoff](00-handoff.md).

| File | Content |
|---|---|
| [00-handoff.md](00-handoff.md) | What to examine first, disagreements, how to reproduce |
| [01-phase1-diagnosis.md](01-phase1-diagnosis.md) | Diagnosis and three candidate mechanisms, written before reading E20–E28 |
| [02-phase2-audit.md](02-phase2-audit.md) | Audit of E21–E28, free-field and glueball calibrations of the purity target |
| [03-phase4-orbit-curvature.md](03-phase4-orbit-curvature.md) | Lattice curvature of the SU(2) gauge-orbit space and the Bakry–Émery window |
| [04-strategy-and-assessment.md](04-strategy-and-assessment.md) | Dependency graph, obstructions, where to invest |
| [05-review-codex-e29-e33.md](05-review-codex-e29-e33.md) | Review of Codex's E29–E33, stress tests, Conjecture H |
| [06-conjecture-h-and-e33.md](06-conjecture-h-and-e33.md) | Conjecture H: proof on SO(3)-flat configurations, criticality of π-flux, limits of the corner method; finite-stride form of E33 |
| [check_e21_constants.py](check_e21_constants.py) | Exact checks of the E21 bootstrap constants |
| [purity_targets.py](purity_targets.py) | Free Maxwell bound and glueball + flux-tube model for $1-B$ |
| [orbit_curvature.py](orbit_curvature.py) | Orbit-space curvature, with built-in sanity checks |
| [stress_e29.py](stress_e29.py) | Worst-case searches for the two E29 constants |
| [conjecture_h.py](conjecture_h.py), [output](conjecture_h_output.txt) | Analytic Wilson Hessian, π-flux perturbations, flux scans, annealing |
| [07-review-e35-e37-and-metastability.md](07-review-e35-e37-and-metastability.md) | Review of E35–E37; metastability obstruction to Euclidean-Poincaré routes |
| [08-review-e38-e41.md](08-review-e38-e41.md) | Review of E38–E41; E41's pair criterion is sharp on the rotor |
| [09-e41-barriers-and-the-hamiltonian-limit.md](09-e41-barriers-and-the-hamiltonian-limit.md) | E41 lossy across barriers at coarse time steps, sharp in the Hamiltonian limit; the open input becomes a ground-state Poincaré inequality |
| [e41_barrier.py](e41_barrier.py), [output](e41_barrier_output.txt) | Double-well rotor: exact gap versus E41's pair constant |
| [10-hamiltonian-limit-theorem-and-lyapunov.md](10-hamiltonian-limit-theorem-and-lyapunov.md) | Theorem: E41 exact in the Hamiltonian limit (tori, conditional on Trotter inputs); Lyapunov drift identity and the local drift lemma it points to |
| [lyapunov_rotor.py](lyapunov_rotor.py), [output](lyapunov_rotor_output.txt) | Lyapunov bound versus exact Poincaré constant on rotors |
| [11-local-drift-lemma-is-false.md](11-local-drift-lemma-is-false.md) | Refutes note 10's local drift lemma: symmetric zero-drift configurations and phase-slip escapes; next test on O(3) |
| [drift_lemma.py](drift_lemma.py), [output](drift_lemma_output.txt) | Exact quantum XY chain: vacuum drift along a high-action bond |
| [12-block-lyapunov-o2-versus-o3.md](12-block-lyapunov-o2-versus-o3.md) | Full block Lyapunov drift: O(3) beats O(2) at moderate coupling, both fail at weak coupling on winding configurations |
| [drift_o3.py](drift_o3.py), [drift_compare.py](drift_compare.py), [output](drift_compare_output.txt) | Exact O(3) and O(2) chains: worst block drift |
| [alien_metastability.py](alien_metastability.py), [output](alien_metastability_output.txt) | Quantum rotor: exact gap versus exponentially small Langevin Poincaré constant |
| [verify_e34.py](verify_e34.py), [output](verify_e34_output.txt) | Independent checks of Codex's E34 proof of Conjecture H |
| [e33_finite_stride.py](e33_finite_stride.py), [output](e33_finite_stride_output.txt) | E33 limit check, one-sided lemma, three criteria on the Z2 strip |
| [orbit_curvature_output.txt](orbit_curvature_output.txt) | Recorded output for $L=2,\dots,6$ |

| [13-review-e47-e48-and-subtracted-doubling.md](13-review-e47-e48-and-subtracted-doubling.md) | E47–E48 verified; the reversal is the $O(a^2)$ half-skyrmion artefact ($E_L=2\pi-6.41/L^2$); subtracted doubling flow positive up to L=16 and tending to ln 2; use artefact-only subtraction $D'$ against 3D O(3) |
| [16-disputes.md](16-disputes.md) | Independent tests of every Codex–Neon disagreement: 2×2 table, XY ratio, E56 counterexample, E53 purity reversal — Codex correct in all four; exact transfer-matrix anchors; one bug of mine found and fixed. Scripts in [`disputes/`](disputes/) |
| [15-audit-e52-e60.md](15-audit-e52-e60.md) | Audit of E52 (rotor comparison) and E60 (tall rectangles): every step checked, all numbers reproduced independently, no errors; E52's Y ≥ .15 hypothesis fails near H ≈ 32 at β = 1.5 — the handover point to the infrared side |
| [audit_e52.py](audit_e52.py), [audit_e60.py](audit_e60.py) | Independent recomputations (outputs in `*_output.txt`) |
| [14-review-e49-e51.md](14-review-e49-e51.md) | E49–E51 verified; E50 = rigorous one-loop running of the stiffness at fixed L; criterion is a uniform margin, not a sign; UV/IR skeleton with the crossover as the only gap |
| [klein_doubling.cpp](klein_doubling.cpp), [klein_doubling.py](klein_doubling.py), [klein_emin.py](klein_emin.py) | Twisted-ratio sampler for any L, driver, minimum-action relaxation; outputs in `*_output.txt` |
| [external-agent-brief.md](external-agent-brief.md) | Brief for external agents: state of play, closed routes, countermodels (incl. Neon's additions), ranked targets. External agents' work lives in [`../neon/`](../neon/README.md). |

Status key used throughout: 🟢 established within stated scope ·
🟡 conditional · 🔵 numerical · 🔴 open · ⚫ refuted.
Nothing outside this folder was modified.
