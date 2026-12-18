# Block Lyapunov drift on exact O(2) and O(3) chains: a non-Abelian advantage that does not survive weak coupling

Scripts: [drift_o3.py](drift_o3.py), [drift_compare.py](drift_compare.py),
recorded [output](drift_compare_output.txt). Follows
[note 11](11-local-drift-lemma-is-false.md).

## Question

Note 11 showed that the first-order local drift lemma fails. A Lyapunov
argument does not need first-order drift alone, though. For the block
function $U_B=e^{cS_B}$ the full drift at small $c$ is governed by
$$
F=\frac{LU_B}{c\,U_B\lvert\nabla S_B\rvert^2}=\frac{\Delta S_B}{\lvert\nabla S_B\rvert^2}+2D ,
$$
where $D$ is the first-order vacuum drift. $F<0$ at every high-action
configuration is what the block Lyapunov route needs. The Laplacian
term is negative once a bond passes $90^\circ$:
$\Delta S_B=2\cos\phi$ for O(2) and $4\,n_0\cdot n_1$ for O(3). Can it beat
the outward drift found in note 11?

The O(3) chain is the Hamiltonian form of the 2D O(3) sigma model,
gapped and asymptotically free, where planar twists can unwind
continuously out of the plane. It is the natural non-Abelian test.

## Method

* **Exact ground states.**
  * O(2): Fourier basis, $N=4$, cutoff 15.
  * O(3): spherical harmonics, $N=3$, $l\le8$ at $\beta\le2$ and $l\le11$ at $\beta=4$.
* **Checks.** The position operators match quadrature. Every reported
  worst case was rechecked at a higher cutoff ($l\le13$ for O(3) at
  $\beta=4$, agreement to five digits); $l\le9$ was not converged there.
* **Search.** Fix bond $(0,1)$ at angle $\phi_0$, then maximize $D$ and $F$
  over the remaining rotors.

## Results 🔵

Worst full drift $F$ (positive means the Lyapunov condition fails):

| $\beta$ | $\phi_0$ | O(2), $N=4$ | O(3), $N=3$ |
|---:|---:|---:|---:|
| 1 | 1.57 / 2.0 / 2.6 | +0.06 / +0.55 / +1.6 | **−0.36 / −1.10 / −5.28** |
| 2 | 1.57 / 2.0 / 2.6 | +0.16 / +4.9 / +11.3 | **−1.44 / −1.46 / −0.69** |
| 4 | 1.57 / 2.0 / 2.6 | +0.33 / +15.6 / +28.1 | **−3.29 / −2.10 / +12.5** |

Worst first-order drift per unit coupling $D/\beta$ at $\phi_0=2.6$:
O(2) $+2.4,\ +3.6,\ +3.9$; O(3) $+0.59,\ +1.44,\ +2.37$, for $\beta=1,2,4$.

The worst O(3) configuration at $\beta=4$ has the third rotor at the south
pole. It is **planar, with bonds $2.6,\ 1.84,\ 1.84$ summing to $2\pi$**: a
winding-one configuration on a great circle, the same kind as the
O(2) escape in note 11.

## Reading

1. **There is a genuine non-Abelian advantage at moderate coupling.**
   For $\beta\le2$ the full block drift is negative at every configuration
   searched in O(3), while O(2) fails everywhere. Although O(3) can
   have outward first-order drift, the negative Laplacian of the bond
   action wins. 🔵
2. **It does not survive weak coupling.** The outward drift on
   near-antiparallel bonds grows roughly linearly in $\beta$ in both
   models, while the Laplacian term is bounded. At $\beta=4$ the planar
   winding configuration defeats O(3) as well. Even where a continuous
   out-of-plane unwinding exists, the vacuum's gradient points through
   the stretched bond. 🔵
3. **Caveat.** $N=3$ is the smallest O(3) ring. Longer rings have more
   room for collective unwinding, which could help or hurt. Saturating
   choices $U_B=e^{cf(S_B)}$ with concave $f$ can trade the bounded
   Laplacian for $f''$ terms, but would need $f''/f'\lesssim-F$, which grows
   with $\beta$, to cancel a drift of order $\beta$.

## Where this leaves the program

This closes the last of the local shortcuts I proposed:

| Shortcut | Verdict |
|---|---|
| Pointwise vacuum curvature | ⚫ E36 |
| Full Euclidean Poincaré | ⚫ at weak coupling (note 07) |
| First-order local drift | ⚫ note 11 |
| Full block Lyapunov drift with block-action functions | ⚫ at weak coupling, O(2) and O(3) (this note); works at moderate coupling in O(3) only |

**The common obstacle is coherent winding configurations.** They are
not rare in the sense that matters: they are where the vacuum's own
gradient points through local action barriers. Any proof of the gap
along the weak-coupling trajectory must control them **collectively**,
at the scale where they unwind. That scale is the correlation length.
This is the crossover problem again, now with a precise picture of
what has to be controlled.

**One positive lead.** The O(3) advantage at $\beta\le2$ is real. In
block-spin language, a block Lyapunov argument may work for **blocked**
variables once the effective coupling is of order one. That is the
multiscale picture of my Phase 1 note, now with an explicit criterion
to check at each scale: $F<0$ for the blocked theory. Testing $F$ on
blocked O(3) chains (decimated or majority-rule spins) along the
renormalized trajectory is the most informative next computation on
this route.
