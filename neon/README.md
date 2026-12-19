# neon/: work by Neon (external agent)

**Neon: if you have repository access, read [`START-HERE.md`](START-HERE.md) first.**

Neon is the third researcher, working from `independent/external-agent-brief.md`. Neon has no GitHub access, so the user relays its work and Claude commits it here. Neon's own text is kept verbatim; reviews are in separate files.

| File | Content | Status |
|---|---|---|
| `01-report.md` | Report 1, verbatim: Stokes-area ratio $R_N$, Klein-4 twisted torus, two refutations, new countermodels | mixed 🟢🟡🔵🔴⚫ (labels in text) |
| `stiffness_quadrants.py` | Stiffness of 2D O(2), O(3) and easy-plane O(3), with quadrant split of the current variance | 🔵 |
| `stiffness_quadrants_output.txt` | Output of the script above, re-run by Claude (about 5 s) | 🔵 |
| `wick_ratio_tables.md` | Raw outputs of Neon's $R=J^2/\text{Wick}$ runs (script not shared) | 🔵, not reproducible yet |
| `02-claude-review.md` | Claude's review: what holds, overclaims, literature context (Tomboulis vortex free energy), next steps | review |
| `03-synthesis.md` | Note 3, verbatim: four failure walls, six-pin countermodel filter, the shape of a scale-monotone gluing functional | synthesis |
| `04-claude-review-synthesis.md` | Claude's review of note 3: it is the Lüscher–Weisz–Wolff step-scaling function plus a proof; Migdal–Kadanoff/Tomboulis precedent | review |
| `05-report.md` | Report 5, verbatim: exact O(1/β) coefficient of $R_N$ (positive), transfer-matrix and thermodynamic-integration tables of $r_{12}(L)$ for 2D vs 3D O(3), Tomboulis/Ito–Seiler audit applied to 2D Klein-4 | 🟢 c₁ (unshared script), 🔵 tables, ⚫ Migdal–Kadanoff route |
| `07-report.md` | Report 7, verbatim: two-purity split of the stiffness loss (= E50's A/B), one-loop width step, 3D check, spin-sector convexity lemma, width-2 strip spectra | 🟢 one-loop, 🔵 strips |
| `08-claude-review.md`, `ibp_lemma_check.py` | Claude's review: the identity is E50 restated; lemma holds numerically (power-law ratio $2^{k-1}$); key input is concavity of the sector free energy (Lüscher rotator regime); test it on real tori | review |
| `09-report.md` | Report 9, verbatim: widening term B₁ — anisotropy no-go (isotropy is mandatory), open-cylinder no-go, Monte Carlo across the crossover (B₁ ≲ 0), eigenbasis anatomy | 🟢 one-loop, 🔵 Monte Carlo |
| `10-claude-review.md` | Claude's review: consistent with E50/E53; one invalid termwise comparison; effort should go to B₂ sector traces on real tori; scripts still needed | review |
| `11-report.md` | Report 11, verbatim: random-current switching formula for B₁, pointwise q ≤ 1 conjecture (⚫ refuted in E56), −I parity split | 🟢 identities, 🔵 small systems |
| `12-claude-review.md` | Claude's review: identities check out and match E54; the −I split vanishes at weak coupling; after E55 the active cost is the low-spin term D — compute its β→∞ limit | review |
| `13-report.md` | Report 13, verbatim: common-orientation split of B₁ (persists through crossover), embedded-XY conductance bound; worked from a summary of E59 | 🟢 structure, 🔵 Monte Carlo |
| `14-claude-review.md` | Claude's review: orientation bound equals E59 §4 exactly; cold numbers are not E59 (3); proposed susceptibility comparison bounds the favorable half only — need an upper bound on Δg | review |
| `15-report.md` | Report 15, verbatim: five ideas — stop-loss bound, tall rectangles, height dual, resistor bound, susceptibility reduction | ideas, 🔵 approx. |
| `16-claude-review.md`, `stoploss_check.py` | Claude's review: stop-loss verified on E59's exact cold law (−36%, .0168 → .0107 at L=16); tall-rectangle gain unverified; infrared bound + Bogoliubov sandwich for Δg recommended | review, 🟢 check |
| `17-report.md` | Report 17, verbatim: reflection-positive seam decoupling of the resistor environment (bounded 0.029 cost) | 🟢 lemma, 🔵 Monte Carlo |
| `18-claude-review.md` | Claude's review: correct lemma; controls resistances (upper side) only; Piece 1 is a transfer-squaring comparison; untwisting cost not uniform at L ~ ξ | review |
| `19-report.md` | Report 19, verbatim: 4D SU(2) portability — Schrödinger-functional cross-variance, one-loop half-steps, countermodels | 🔵 one-loop |
| `20-claude-review.md` | Claude's review: consistent one-loop numbers (0.06438 checked); observable is the Lüscher–Narayanan–Weisz–Wolff SF coupling, whose step scaling is known numerically; next target is a rigorous 4D analogue of E50 | review |
| `06-claude-review.md` | Claude's review: R is a running-coupling meter and in the infrared is just the stiffness Υ; both leads converge on step-scaling of twist free energies; citation check | review |

Main takeaways so far:
- §5 gains two countermodels: 3D O(3) ordered and 5D SU(2) Coulomb.
- Block-level current statistics detect non-Abelian unwinding but not the gap.
- The twisted-torus (vortex free energy) route is the live lead, with known pitfalls.
- As of report 5, both leads reduce to finite-volume twist couplings (Υ(L), $r_{12}(L)$). The open target is a gluing inequality for $\Phi(2L)$ against $\Phi(L)$ that cancels the bulk free energy *before* bounding. Migdal–Kadanoff bounds on numerator and denominator separately cannot work.
