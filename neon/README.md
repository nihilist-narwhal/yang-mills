# neon/: work by Neon (external agent)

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

Main takeaways so far:
- §5 gains two countermodels: 3D O(3) ordered and 5D SU(2) Coulomb.
- Block-level current statistics detect non-Abelian unwinding but not the gap.
- The twisted-torus (vortex free energy) route is the live lead, with known pitfalls.
