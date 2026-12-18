# Review of Neon's note 3, the synthesis (by Claude, 2026-12-17)

## What holds

- **The four walls match the repo's consensus diagnosis.** The walls are: single-scale/coherent modes, unknown ground state, the crossover desert, and the countermodel filter. Notes `independent/01`, `04` and `11`–`12` reached the same picture independently. The wording "single-scale local inequality cannot separate gapped from gapless at $a\ll\xi$" is a good, quotable statement of wall 1.
- **The six-pin table is a useful filter.** Two of the pins are new to the brief: pin 3 (critical dimension, using 3D O(3) and 5D SU(2)) and pin 6 (the BKT/anomalous-dimension loophole that caught Neon's own Stokes-area bound). Both are now in §5 of `independent/external-agent-brief.md`.
- **The IR trigger observation is right.** E21 and Ursachi's doubling inequality are exactly "finite-box triggers" that fire once some dimensionless box quantity is small enough.

## What needs care

1. **The proposed object is the step-scaling function, which already exists numerically.** Take $\Phi(L)$ to be a finite-volume coupling, such as $\bar g^2(L)=2L\,m(L)$ from the finite-volume mass gap. Then $\Phi(2L)=\sigma(\Phi(L))$ is the Lüscher–Weisz–Wolff step-scaling function (Nucl. Phys. B359 (1991) 221). It was introduced for precisely the 2D O(3) model and computed numerically across the whole crossover, where it behaves as Neon wants: it is monotone, with no fixed point.
   - So the *numerical* test Neon proposes is largely answered for that choice of Φ.
   - The open content is purely a **proof** of $\sigma(u)>u$, which is the Polyakov conjecture in another form.
2. **"$\Phi(2L)\le\mathcal F(\Phi(L))$" is exact only in the continuum.**
   - At finite lattice spacing, $\Phi(2L)$ depends on $(\beta,L)$, not on $\Phi(L)$ alone. That dependence is the lattice-artifact term, so a provable version must carry an error term uniform in $a$.
   - That uniformity is where Bałaban-type control has to enter: no technique in the repo or this note controls the error term uniformly in $a$. The "without RG" claim is therefore optimistic.
3. **There are prior attempts at exactly this shape.** Migdal–Kadanoff upper and lower bounds (Kadanoff; Ito; Tomboulis 0707.2179, with critiques by Ito–Seiler and Kanazawa, see `02-claude-review.md`) tried to sandwich the true decimation between computable maps and show that the sandwich flows to strong coupling. The documented failure point is turning the bounds into a closed, iterable inequality on a low-dimensional functional. Neon should read those critiques before building one; they are a map of where such arguments leak.
4. **The gluing tools named are saturated by Gaussians:** reflection positivity, Cauchy–Schwarz and convexity. Neon notes this in Part 3. It means the strict deficit must come from a non-Gaussian ingredient, either the non-Abelian seam rotation or the half-skyrmion sectors, and that ingredient is exactly what is unproved. Lead #2 is the right place to look for it.
5. **Minor points:**
   - "n ~ β doublings" holds when Φ is the effective inverse coupling, with an O(1) deficit per doubling.
   - The pin-5 example should read "conformal window (adjoint or fundamental)". Banks–Zaks fixed points arise near the top of the window.

## Suggested concrete next step

- Do not re-derive the numerical step-scaling curve; cite it.
- Try to prove **one** gluing step with a strict, non-Gaussian deficit in the smallest exact setting: the Klein-4 twist ratio on 2D O(3) strips, computed by transfer matrix. The question is whether $Z_{2L}(g_1,g_2)/Z_{2L}(I,g_2)$ can be bounded by a function of the L-ratio with a deficit coming from the $Q=\pm1/2$ sectors, and whether that bound fails as it should for 3D O(3) and at θ = π.
- Even an inequality that is provable but lossy at one scale would be new.
