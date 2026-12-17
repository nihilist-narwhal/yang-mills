# E21. Reading log and priorities, 17 December 2026

[Pairing calculation](E21-pairing.md) · [Earlier source review](sources.md)

**Coverage.** I screened titles and selected abstracts from 4,951
distinct numeric IDs parsed from [mirrored arXiv RSS](https://github.com/ehijano/rss_fetch)
for December 1–17 in hep-lat, math-ph, math.PR, cond-mat.stat-mech
and quant-ph. This includes cross-lists and updates to older papers.
[Example feed](https://github.com/ehijano/rss_fetch/blob/main/rss_data/math-ph/2026-12-17_math-ph.xml).
I read selected Hexagon works through author-hosted sources, including
the December 17 release below. No live Hexagon index scan. I inspected
source files and selected statements in the OpenAI and Anthropic
repositories. No Lean rebuild or independent verification of the papers.
The assessments below concern usefulness for this project.

## First choice — periodic purity plus replica exchange

1. [OpenAI, periodic spin-one Haldane gap, introduction](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/build/introduction.tex)
   and [scalar audit](https://github.com/openai/math/blob/main/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026/verification/computations/scalars/check-bootstrap-scalars.py).
   Squaring and normalizing sharply improves a nearly pure distribution.
   Two directions of one partition function trade time for length.
   The paper supplies a numerical verification pipeline. I found no
   Lean link for family 268 in the release contents.
2. [Grover, arXiv:2611.07400](https://arxiv.org/abs/2611.07400),
   [abstract mirror](https://github.com/ehijano/rss_fetch/blob/main/rss_data/cond-mat.str-el/2026-11-06_cond-mat.str-el.xml).
   Extension to higher dimensions and to several near-degenerate
   states by symmetry twists. The distinction matters for flux sectors.
   Also see [Sussman and Alpöge, working archive](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment),
   credited for the directional criterion by Francescato.
3. [Francescato, Hexagon 2612.00919v3](https://hexagonmath.org/2612.00919v3)
   ([source](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/main/paper-2026-v4/paper.tex)).
   Claims a volume-uniform **three-dimensional** SU(2) lattice gap in
   the stated band through 1.80 with computer-assisted finite input.
   The [December 17 follow-up draft, §3](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/main/paper-new-2026/paper.tex)
   gives a particularly useful way to enlarge rectangular slices one
   direction at a time. The author [separates the new draft from the
   published preprint and describes the review limits](https://github.com/altair-veyr/su2-3d-lattice-gap).
   E21 uses the scalar reasoning without assuming the numerical
   certificates or extending the author's couplings to four dimensions.
4. [Hexagon 2612.02333](https://hexagonmath.org/2612.02333)
   ([continuum note](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/main/note-continuum-2026/note.tex))
   and [2612.02790](https://hexagonmath.org/2612.02790)
   ([flux note](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/main/note-flux-2026/note.tex)).
   Keep a separate account of center twists and the neutral spectrum.
   Cheap twists alone can miss neutral excitations. The three-dimensional
   physical scaling of the coupling cannot be copied to four dimensions.

## What the formal releases add

* [OpenAI Yang–Mills, November 4 comparators](https://github.com/yang-mills-group/OpenAI-YM-20261104)
  and [assessment index](https://github.com/yang-mills-group/submissions).
  The comparator description explicitly excludes a mass gap and
  uniqueness of the infinite-volume limit. For E21 this means
  checking the order of limits on fixed physical tori.
* [OpenAI O(4) introduction](https://github.com/openai/math/blob/main/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/01-introduction.tex).
  A second route worth testing is **detector completeness**. The
  manuscript bounds correlations of even and odd spin monomials by
  different powers of a basic spin correlation and uses polynomial
  density. Its [Lean scope note](https://github.com/openai/math/blob/main/lean/docs/215.md)
  and [comparator statement](https://github.com/openai/math/blob/main/lean/ComparatorChallenges/ClassicalON.lean)
  concern finite two-dimensional O(n) spin correlations. The full
  O(4) transfer asymptotic is outside that statement. SU(2) as a
  manifold being a three-sphere does not turn Wilson plaquettes into
  ferromagnetic nearest-neighbor spins. A gauge counterpart would
  have to control relative orientations and higher representations.
* [OpenAI Laughlin Fock proof entry](https://github.com/openai/math/blob/main/lean/OAI/Analysis/LaughlinFock/Main.lean),
  [square splitting](https://github.com/openai/math/blob/main/lean/OAI/Analysis/LaughlinFock/SquareSplitting.lean)
  and [scope](https://github.com/openai/math/blob/main/lean/docs/269.md).
  The reusable idea is to split $H^2-\gamma H$ into finite certificates
  and a positive tail. A Wilson application needs a new decomposition.
  The [December 14 arithmetic release](https://github.com/openai/math/blob/main/lean/docs/385.md)
  has a narrower formal scope than all companion papers. I found
  no concrete bridge from that arithmetic to exchange of Wilson slices.
* [Anthropic formal-math](https://github.com/anthropics/formal-math),
  [invariant-subspace statement](https://github.com/anthropics/formal-math/blob/main/isp-hilbert-spaces/Statement.lean),
  [solution](https://github.com/anthropics/formal-math/blob/main/isp-hilbert-spaces/Solution.lean)
  and [construction](https://github.com/anthropics/formal-math/blob/main/isp-hilbert-spaces/paper.tex).
  The tower uses cyclic nilpotent blocks and perturbations. A nonzero
  self-adjoint nilpotent is impossible. The Wilson transfer is
  self-adjoint, so this mechanism does not carry over. The useful
  practice is the [explicit audit of deviations between paper and Lean](https://github.com/anthropics/formal-math/blob/main/isp-hilbert-spaces/DEVIATIONS.md).

## Additional tests suggested by this month's listings

* [Xu, 2612.10362](https://arxiv.org/abs/2612.10362). Constant-fiber
  lifts and paired-block mixing in finite-group quantum doubles.
  Check gauge lifts sector by sector. Continuous stabilizers and
  curvature spoil the simplest flat-box argument.
* [Jha et al., 2612.04479](https://arxiv.org/abs/2612.04479).
  Their truncated model includes fermions. The reported difficulty
  capturing closed-loop entanglement is a useful warning for
  compression of the far slice. Keep a measured residual.
* [Rozmán, Molnár and Schuch, 2607.19078](https://arxiv.org/abs/2607.19078)
  and [Rouzé and Stilck França, 2610.03578](https://arxiv.org/abs/2610.03578),
  both in the December 3 update feeds. Local ground-space overlap
  and block Gibbs-sampler criteria are possible comparisons. One
  would need a physical transfer comparison and uniform truncation bounds.
* [Boban et al., 2612.26738](https://arxiv.org/abs/2612.26738),
  December 17, and [Ke Shih's Hexagon 2612.00325v2](https://hexagonmath.org/2612.00325v2)
  with [later formal work](https://github.com/KeShih/proper-coloring-rapid-mixing).
  Tree updates and a local curvature budget are suggestive for
  constrained variables. Color availability at large degree is
  a specific resource missing from the Wilson problem. Even fast
  sampling of configurations would need a separate argument to
  imply decay in physical time.
