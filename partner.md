# A mode hidden from the entire size history

[Map](proof-map.md) · [One-site limit](valley.md) · [Delayed size response](delayed.md) · [Check](check_retained.py)

**Decision.** Retaining a second loop size almost closes one
slow prediction numerically. It misses a whole symmetry sector.
In the one-site weak-coupling limit the missing sector has the
same lowest energy as the sector odd under exchanging two loops.
The correspondence works for both two and three spatial loops
with all pairs interacting equally. This tests which observations
to keep. It does not give a volume-independent decay estimate.

## 1. An exact blind spot

Use the stationary center-even transfer of [valley §1](valley.md)
and write $q_i=(s_i,v_i)$, $A_i=|v_i|^2$. The two readings are
$$
                 D=A_1-A_2,\qquad C=2s_1s_2\,v_1\cdot v_2 .
$$
Both are invariant under simultaneous conjugation and each
center flip. The scalar product can be obtained from a relative
trace by $v_1\cdot v_2=\operatorname{Re}(q_1q_2^{-1})-s_1s_2$.

Invert just the first loop **at all times**, $q_1\mapsto q_1^{-1}$.
This is a reflection of its vector part. Every temporal kernel
factor is unchanged because it uses a four-dimensional dot product.
Every magnetic term is unchanged because it uses the squared
cross product. The unique positive ground state shares this
symmetry. Consequently for the sigma field $\mathcal A$ of all
sizes at every integer time,
$$
     E[C(t)\mid\mathcal A]=0,\qquad
     \Pr(C(t)>0\mid\mathcal A)=1/2 .
$$
Indeed the transformation preserves the path law and fixes
the full record while reversing $C(t)$. Zero has probability
zero by absolute continuity. The same mean-zero argument
applies to every integrable inversion-odd reading. Adding all
individual commutator energies, which also ignore the sign,
does not help. This assertion concerns a single signed reading.
Products at two times can be inversion even.

## 2. How slow can an invisible mode be?

Let $g_S$ and $g_I$ be the negative logs of the largest transfer
eigenvalue relative to the ground eigenvalue on the sectors
odd under the swap $S$ of loops 1 and 2 and the inversion $I$
of loop 1, respectively. Work throughout on conjugation-invariant
and center-even functions. At fixed number $d\ge2$ of spatial
loops with complete equal-weight interactions,
$$
      g_I/g_S\longrightarrow1\qquad (\beta\to\infty).
$$
There is no presumption that $g_S$ is the full even gap.

**Proof.** Put $h=\beta^{-1/3}$. The compactness and min–max
argument in [valley §3](valley.md) works on either odd sector:
the folded coordinates commute with the swap and inversion,
the projectors $(1-S)/2,(1-I)/2$ preserve the compact smooth
core, and their ranges are closed under strong convergence.
Hence the two gaps divided by $h$ converge to the corresponding
lowest oscillator energies minus the common ground energy.
Both differences are positive by simplicity and compactness.

Write $X$ for the matrix with columns $x_i$ in that oscillator.
The potential for unit weights is
$$
  2\sum_{i<j}|x_i\times x_j|^2=
  (\operatorname{tr}X^T X)^2-\operatorname{tr}((X^T X)^2).
$$
Thus the entire limiting Hamiltonian commutes with orthogonal
mixing of the **loop labels** on the right, in addition to color
rotations on the left. In that label space the swap is reflection
normal to $(e_1-e_2)/\sqrt2$ and inversion is reflection normal
to $e_1$. They are conjugate by an orthogonal mixing preserving
the color-invariant space. This intertwines their full limiting
odd spectra, proving the claim.

**Observable version.** After folding $s_i>0$ and dividing
$D,C$ by $h^2$, their limiting polynomials are
$|x_1|^2-|x_2|^2$ and $2x_1\cdot x_2$. Replacing the first
two columns by $(x_1+x_2)/\sqrt2,(x_1-x_2)/\sqrt2$ exchanges
these polynomials. The unique positive ground state is invariant.
The moment bounds and spectral convergence in [valley §3](valley.md)
therefore give identical limiting normalized autocorrelations
at **every** lag $\lfloor t/h\rfloor$, $t>0$. This comparison
does not require the polynomials to be eigenfunctions or to
overlap any particular level. At fixed lattice coupling only
the discrete symmetries used in §1 are asserted.

## 3. Which additional reading helps?

The two-loop computation uses the same quadrature and two
harmonic cutoffs per coupling as [check_valley.py](check_valley.py).
The lowest nonconstant numerical mode is swap-odd. A separate
eigensolve restricted to odd angular degrees finds the leading
inversion-odd mode. The parity and eigenvector residuals are
checked directly.

| $\beta$ | Swap-odd rate | Inversion-odd rate | Ratio | Squared overlap with $D$ in first sector | Squared overlap with $C$ in second |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.76320 | 1.65181 | 2.16433 | 0.98623 | 0.96648 |
| 16 | 0.54142 | 0.65233 | 1.20484 | 0.83435 | 0.86669 |
| 64 | 0.43994 | 0.45571 | 1.03584 | 0.98309 | 0.97182 |
| 256 | 0.29712 | 0.30089 | 1.01266 | 0.99439 | 0.99197 |
| 1024 | 0.19238 | 0.19331 | 1.00481 | 0.99694 | 0.99627 |

At $\beta=1024$ let $p$ be the conditional expectation of
centered $A_1$ ten steps ahead given the full current slice.
Its variance is about 1.61% of the future reading's variance.
Below, percentages refer to the fraction **of that prediction**
recovered, or the fraction of the appropriate mode variance
recovered. The angle $z$ is the dot product of the two unit
axes in the folded hemisphere, signed.

| Current data | Prediction $p$ | Swap-odd mode | Inversion-odd mode |
|---|---:|---:|---:|
| $A_1$ | 94.75% | 57.03% | 0 |
| $A_1,z$ | 94.81% | 58.50% | 82.40% |
| $A_1,A_2$ | 99.35% | 99.99996% | 0 |
| $A_1,A_2,z$ | 100% | 100% | 100% |

The last row is completeness of the two-loop orbit coordinates.
For the hidden
mode $z$ alone as a linear regressor gives about 68.89%,
while the weighted relative reading $C$ gives 99.63%.
The other partial-data entries use arbitrary functions of
the retained coordinates on the quadrature grid. With weighted
ground vector $u$ and state $w=u f$, the projected state is
$u\sum_{\rm hidden} u w/\sum_{\rm hidden}u^2$.
The decimal values are diagnostics, not certified continuum
errors. The disappearance in the inversion-odd column for
sizes is exact by §1.

## 4. Where this stops

At one site the magnetic terms are commutator squares. In an
extended lattice, independently inverting a link generally
changes its plaquettes. The proof cannot be copied to each cell.
The next question is whether one can control relative orientation
**between** cells with a volume-independent estimate. A useful
first comparison is a nondegenerate spatial plaquette connecting
different sites, retaining the size data in one run and a relative
trace in another. The earlier [short-loop reconstruction](relative.md)
addresses exact information content, not its decay rate.
