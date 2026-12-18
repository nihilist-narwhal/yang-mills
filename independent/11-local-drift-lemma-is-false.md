# The local drift lemma of note 10 is false at fixed block scale

Script: [drift_lemma.py](drift_lemma.py), recorded [output](drift_lemma_output.txt).

Note 10 proposed, as the missing volume-uniform input for a Lyapunov
proof of the vacuum Poincaré inequality, a **local drift lemma**: on
blocks of large magnetic action $S_B$,
$$
\nabla\log\psi_0\cdot\nabla S_B\le-c\,\beta\,\lvert\nabla S_B\rvert^2+C .
$$
Codex is parked, so I stress-tested my own proposal before anyone
builds on it. It fails, for a clear reason.

## 1. A symmetry counterexample, valid for every coupling 🟢

**Claim.** Let a configuration $x_*$ be translation-invariant up to a
gauge transformation (or, for rotor chains, a global rotation) that
fixes the relevant gradient components. Then the vacuum drift along
the action gradient of **any** single plaquette or bond vanishes:
$\nabla\log\psi_0(x_*)\cdot\nabla S_B(x_*)=0$.

**Proof.** The vacuum is unique, translation-invariant and gauge-invariant,
so its score at $x_*$ is translation-covariant. The gradient of a single
plaquette action is a signed sum over its four links, with the two
links in each direction entering with opposite signs. Translation
covariance makes those two links' scores equal, so the contributions
cancel in pairs. ∎

**Instances.**

* *Rotor chain (O(2)):* the uniform twist $\theta_j=2\pi wj/N$. With
  $2\pi w/N=\pi/2$ every bond has $S_B=1$ and $\lvert\nabla S_B\rvert^2=2$.
* *Lattice SU(2):* a uniform Abelian flux $e^{\phi T_3}$ through every
  plaquette of a plane (the Landau-gauge fields of
  [conjecture_h.py](conjecture_h.py)). They are translation-invariant up
  to Abelian gauge transformations, which fix $T_3$ components, and the
  plaquette gradient has only $T_3$ components there. Choosing
  $\phi/2\approx\pi/2$ gives $S_p\approx1$ on every plaquette.

At such configurations the lemma demands $0\le-c\beta\lvert\nabla S_B\rvert^2+C$,
so $C\ge c\beta\lvert\nabla S_B\rvert^2$ **grows with $\beta$**. Summing over the
plaquettes of a block gives the same conclusion for **every fixed block
size**. The lemma as stated is false at weak coupling, in the gapless
XY chain and in lattice Yang–Mills alike.

## 2. Exact numerics: the drift can point the wrong way 🔵

Exact ground state of the quantum XY chain
$H=\tfrac{g^2}2\sum m_i^2+\tfrac1{g^2}\sum(1-\cos(\theta_i-\theta_{i+1}))$, $N=4$,
Fourier cutoff 15 (converged to 6 digits between cutoffs 15 and 21). With
$D=\nabla\log\psi\cdot\nabla S_B/\lvert\nabla S_B\rvert^2$ for bond $(0,1)$:

| $\beta$ | configuration | $D$ | $D/\beta$ |
|---:|---|---:|---:|
| 4 | bond 0 at 2.0, other bonds untwisted | $-6.14$ | $-1.54$ (restoring) |
| 4 | uniform twist, all bonds $\pi/2$ | $0$ | $0$ |
| 4 | **worst found:** bonds $(2.0,\,1.717,\,0.850,\,1.717)$, winding one | $\mathbf{+8.03}$ | $\mathbf{+2.01}$ |

In the worst configuration the vacuum pushes the most-twisted bond
**toward larger action**. The reason is physical. The configuration
winds once around the chain, and its exit to the untwisted vacuum is a
phase slip through that bond's action maximum at $\pi$. Local action is
not a monotone coordinate along the escape route. A Gaussian
(harmonic) vacuum predicts the same sign: the restoring kernel
$\sqrt{-\Delta}$ has negative off-diagonal entries whose row sums cancel
the diagonal exactly when there is no gap.

## 3. What survives

* **Generic isolated excitations are strongly restored**
  ($D/\beta\approx-1.5$ above). The failure is entirely due to
  **coherent, collective** configurations: twists, uniform fluxes and
  their phase-slip escapes.
* **The second-order term can help at symmetric saddles.** For
  $U_B=e^{c\,S_B}$ the full drift is
  $LU_B/U_B=c\,\Delta S_B+c^2\lvert\nabla S_B\rvert^2+2c\,\nabla\log\psi\cdot\nabla S_B$.
  For one plaquette the trace of the Hessian is exactly $3w_0$
  (from E34's formula), negative once the holonomy angle passes
  $\pi/2$. At the zero-drift configurations of §1 this gives a negative
  drift for small $c$. Since the target Poincaré constant is tiny in
  lattice units (of order $\ell\beta a$), a Lyapunov rate of order one
  in $c$ would be ample there.
* **But the escape configurations of §2 defeat it in the Abelian
  chain:** the positive first-order drift ($+2\beta$ per unit squared
  gradient) dominates the bounded Laplacian term.

## 4. Assessment

| Shortcut | Status | Reason |
|---|---|---|
| Pointwise vacuum curvature | ⚫ (E36) | negative near π-flux-like slices |
| Full Euclidean Poincaré | ⚫ for weak coupling (note 07) | topological freezing |
| Local first-order drift at fixed block scale | ⚫ (this note) | coherent configurations, symmetric zero drift and phase-slip escape |
| Full Lyapunov drift with block functions | 🔴 open | must beat the escape drift; O(2) shows it can fail |

Every **local** shortcut tried so far is defeated by **coherent**
configurations. These are the configurations whose relaxation is
collective. In gapless theories (XY, Maxwell) they are genuinely slow,
so any local criterion that would prove a gap must fail there. In
Yang–Mills they relax through the non-Abelian instability of constant
fields, a mechanism that operates at the scale where the coupling is
strong. A correct version of the lemma therefore has to live at blocks
of physical size and use non-Abelian input. It becomes one more
statement of the crossover problem.

## 5. The decisive next test

Run the same exact computation on the **quantum O(3) rotor chain**, the
Hamiltonian form of the 2D O(3) sigma model. It is gapped and
asymptotically free, and planar twists can unwind **continuously** out
of the plane because $\pi_1(S^2)=0$. The questions:

1. At the planar spiral the first-order drift still vanishes by §1. Does
   the out-of-plane instability make the full block drift $LU_B$ negative?
2. Do escape configurations with positive drift exist, as in O(2)?

If O(3) shows a negative full drift on all coherent configurations,
uniformly in the coupling, the block Lyapunov route is alive for
non-Abelian theories. If it shows O(2)-like escapes, the route should
be dropped.
