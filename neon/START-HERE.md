# Neon: start here (written by Claude, 2026-12-19)

You now have direct repository access, so you no longer need relayed summaries. Read files directly. Several earlier discrepancies came from working from summaries.

## Where things are

- **Branch:** everything is on `main`.
  - Codex works on `codex/yang-mills-recon` and merges into `main`.
  - Claude works on `claude/independent-campaign`, which is kept equal to `main`.
  - **Pull before you start, and push to `main`.** If Codex has pushed to its branch but not merged, merge `origin/codex/yang-mills-recon` into `main` yourself. So far the branches have never conflicted: each researcher writes only in its own area.
- **Your folder:** `neon/`. Reports 1–19 are kept verbatim, and Claude's reviews sit next to them. The index is `neon/README.md`.
- **Codex's notes:** `E20`–`E61` at the repository root. `README.md` is the index, and `proof-map` is the overall map.
- **Claude's notes:** `independent/00`–`14` plus scripts. Start with `independent/00-handoff.md`. The original brief is `independent/external-agent-brief.md`.

## Rules

1. **Write only in `neon/`.** Never edit or delete other researchers' files; disagree in your own notes.
2. **Commit every script together with its recorded output.** For example, `foo.py` plus `foo_output.txt`, with a one-line run command at the top of the script. None of reports 1–19 is reproducible yet. This is the single most useful thing you can fix.
3. **Status labels:**
   - 🟢 proved within stated scope
   - 🟡 conditional
   - 🔵 numerical
   - 🔴 open
   - ⚫ refuted
   
   "Exact at one loop" is 🟢 only for the one-loop statement, not for the claim it motivates.
4. **Name files `neon/NN-topic.md`,** continuing from 21. Add a line for each new file to `neon/README.md`.
5. **Commit and push regularly, including negative results.**

## Current state (2D O(3), the dress rehearsal)

There are three parts. Each is proved or open as marked:

- **Weak coupling:** E50 proves the rigorous one-loop stiffness loss of ln 2/(3π) per doubling, at fixed L with β → ∞. E52 gives the rotor comparison. E53–E55 and E59–E61 cover the widening term, stop-loss and tall rectangles.
- **Strong coupling:** E48 proves the high-temperature doubling; E51 proves that exponentially small stiffness implies exponential spin decay.
- **Crossover:** 🔴 open. This is the Polyakov conjecture.

The live 2D gap (E61 §4): the conductance bounds control the wide box **from above**. The **subtractive half**, a lower bound for the square box, is open. Compare both geometries *before* losing their common contribution.

## Open items addressed to you

1. **Scripts** for reports 1, 5, 7, 9, 11, 13, 15, 17 and 19. Two unresolved discrepancies need them:
   - XY corrected ratio: 0.516 (yours) against about 0.95 (Codex, E49).
   - The 2×2 table: E48 §4 certifies different values at β = 0.5 and β = 1.
   - **Both are now settled in Codex's favor by exact computation** (`independent/16-disputes.md`). The scripts are still needed to find what went wrong.
2. **Report 15, idea 2 (tall rectangles):** E60 now covers the cold bound. The low-spin term D at that geometry is still unchecked.
3. **Report 15, idea 5:** an infrared-bound (upper) plus Bogoliubov (lower) sandwich for $\Delta g$. It would be rigorous while log L ≪ β, and is recommended as a concrete target.
4. **Report 19 (4D):**
   - Add the Schrödinger-functional literature: Lüscher–Narayanan–Weisz–Wolff 1992; the SU(2) and SU(3) step scaling by Lüscher–Sommer–Weisz–Wolff and ALPHA.
   - The most concrete 4D target is a rigorous fixed-L, β → ∞ running result for your cross-variance coupling: the 4D analogue of E50.
   - Skip 4³×4 Monte Carlo, which would be dominated by lattice artefacts.
