# What is established, reported or still needed?

Reconnaissance snapshot, 16 December 2026 (US Central).
The list is selective. Source claims here retain their original
scope. We did not rerun the Yang–Mills Lean builds or certify the
recent manuscripts.

## Target and starting point

* [Clay status](https://www.claymath.org/millennium/yang-mills-the-maths-gap/)
  listed the problem as unsolved when checked. [Jaffe and Witten,
  §4, p. 6](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)
  require nontrivial quantum Yang–Mills on four-dimensional
  Euclidean space for **any compact simple gauge group**,
  appropriate axioms and no positive spectrum below some
  $\Delta>0$, with finite mass. The discussion includes
  gauge-invariant local equations and short-distance physics.
  An area law is a different observable.
* [Yang–Mills group, 10 November, pp. 1 and 8–9](https://github.com/yang-mills-group/YM/blob/main/docs/assessment-1.pdf).
  The assessors judge that the October OpenAI submission constructs
  Wightman theories by a continuum limit at fixed physical
  volume, a **subsequential** infinite-volume limit and
  decomposition into character phases. They report a clean
  Lean rebuild, axiom audit and Comparator checks. A phase has
  clustering. A mixture need not cluster. They explicitly leave
  a positive gap and uniqueness across volume subsequences open.
* [25 November assessment](https://github.com/yang-mills-group/submissions/blob/main/docs/assessments/november-4-assessment.pdf)
  and [review provenance](https://github.com/yang-mills-group/submissions).
  The later submission adds all finite orders of matching to a
  specified perturbative reference. Agreement with conventional
  perturbation theory remains under review. Human review of the
  later analyses is limited. This is not a Clay determination.
* [OpenAI, 15 November informal presentation](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf).
  The introduction excludes a gap claim. In §24, exponential
  decay for a conditional covariance at a fixed blocking step
  concerns a constrained kernel. In §46, Theorem 46.1 and
  (46.4)–(46.5) bound positive low-energy spectral weight by
  $O(E^2)$ and heat tails by $O(t^{-2})$ for compact word
  vectors. These two estimates have very different meanings.
  [Our conditional test](visibility.md) starts with the second
  setting. It neither audits that construction nor assumes
  uniqueness of all large-volume limits.
* [Dybalski, Stottmeister and Tanimoto, 2612.00046v1](https://arxiv.org/abs/2612.00046v1)
  discuss the intended problem and interpretation of the
  ultraviolet construction. Keep the choice of observables
  explicit when invoking a reconstruction.

## Regimes to use as controls

| Work | What to test | Why it is limited |
|---|---|---|
| [Chatterjee, Yang–Mills for probabilists, §5](https://arxiv.org/abs/1803.01950) | Separate fixed-coupling decay from uniform control after scaling. | A historical survey, predating the 2026 submissions. |
| [Shen, 2611.39042v1, Theorem 1.2 and (2.2)–(2.4)](https://arxiv.org/abs/2611.39042v1) | Two replicas, marked plaquettes and a uniform decay estimate for plaquette correlations when paired orientations may have arbitrary coupling. | In four dimensions the other orientations must remain small. The marking probability bound tends to one at large inverse coupling. |
| [Misumi, 2612.00849v1, Theorems 1–5](https://arxiv.org/abs/2612.00849v1) | Weak-coupling test of how charged and neutral spectra differ. | Twisted $SU(2)$ on $\mathbb R^2\times T^2$ with fixed compact lattice size. Flux removes zero modes. The fixed-size weak-coupling gap cannot be extrapolated to $\mathbb R^4$. |
| [Bao, 2608.02452v1](https://arxiv.org/abs/2608.02452v1) | Compare decoding observables with the information seen by gauge-invariant probes. | A topological sector or an area observable need not see the full positive-energy space. |
| [Faizal and Shabir, 2606.19362v1](https://arxiv.org/abs/2606.19362v1) | A competing broad claim for $SU(N)$. Check the proposed entry from strong coupling into the weak-coupling domain, with uniform constants and a fixed physical scale. | This report has not validated the matching or the gap claim. No inference of acceptance from a preprint or journal listing. |

## What a lattice estimate must survive

If a single step is time $a$ and the first positive lattice energy
is $m_a$, the physical energy is $m_a/a$. Positivity of $m_a$
at every $a$ leaves this ratio undetermined. Conversely, requiring
a fixed contraction at *one* lattice step can incorrectly demand a
diverging physical mass. A viable target uses $n\sim T/a$ steps
and a vacuum-filtered family dense in the reconstructed theory.
A finite box can have tunnelling or global flux states irrelevant
to a fixed phase. A few local Wilson loops can also miss a genuine
light sector. Follow the construction's order of limits at fixed
test supports and time before growing the separation.
