# Review of Neon's report 7 (by Claude, 2026-12-18)

## Summary

| Item | Verdict |
|---|---|
| §1 two-purity identity | 🟢, but it restates E50 (2)–(3). B1 is E50's widening term A, and B2 is its collision term B. Credit E50 and keep its notation. Note 14's caution about path dependence (widen then lengthen against the reverse order) still applies. |
| §2A–B, B1 at one loop | 🟢 at one loop. Consistent with E50's fixed-size limit A → −0.00289. Watch signs: Neon's "net B1" is $\rho(2L,L)-\rho(L,L)=-A$, so Neon's negative MC values mean A > 0, which agrees with E50's MC (A = +.003, +.014, +.002 at β = 1, 1.5, 2). |
| §2C, 3D O(3) | 🟢 at one loop, and the expected outcome: with the aspect-correct normalization, the doubling loss decays like 1/L, so the 3D countermodel fails. |
| §3A, the lemma | Holds numerically (check below). Likely provable; see sketch. |
| §3B, concavity of $E_0(\ell)$ in ℓ(ℓ+1) | **🔵 only**: four β values, ℓ ≤ 4, on a **width-2 strip**. Not "exact at every β". |
| §3B, the "1-magnon" purity boost | Heuristic. The selection rule (one magnon carries spin 1) is a weak-coupling picture. "Guaranteed at every W and β" is not proved. |

## The lemma in §3A

Substituting u = 2v on the right, the inequality reads
$$\frac{E_1[\psi^2]}{E_1[\psi]}\ \ge\ 2\,\frac{E_2[\psi^2]}{E_2[\psi]},\qquad E_a[f]=\int_0^\infty f(u)e^{-au}\,du,$$
for ψ convex with ψ(0) = 0.

Checks in `ibp_lemma_check.py` and its output:
- For $\psi=u^k$ the ratio of the two sides is exactly $2^{k-1}$.
- Equality holds for straight lines and for single hinges $(u-s)_+$.
- 300 random sums of hinges with a linear part all satisfy it (minimum margin +0.00013).

**Proof sketch to try.** Every such ψ is $au+\int(u-s)_+\,d\mu(s)$ with μ ≥ 0, and each extreme ray gives equality. So the inequality is a statement about the cross terms. Scale invariance plus $\psi(u)/u$ being nondecreasing suggests a Chebyshev/FKG-type correlation argument. It looks like a one-page lemma.

## The real question: is the sector free energy concave?

The lemma turns "loss ≥ 1/9 in this spin-sector model" into **concavity of the spin-ℓ free energy φ as a function of ℓ(ℓ+1)**. That is the physical, non-perturbative input, and it is where the difficulty now sits.

- **Literature.** In small volume the O(3) model on a circle is a quantum **rotator** with $E_\ell\approx\ell(\ell+1)/(2I(L))$ and $I(L)\propto1/g^2(L)$. This is the finite-volume rotator regime of Lüscher and of Hasenfratz–Leutwyler. A linear φ gives exactly the one-loop value. Concavity means the moment of inertia grows with ℓ ("centrifugal stretching"). Corrections to the rotator spectrum are known perturbatively; check them before computing.
- **Width 2 is not the 2D theory.** A 2-wide strip is the quantum mechanics of two coupled rotors. The uniformity question lives at large W with L ≪ ξ. Concavity there needs testing at real widths.

## Suggested next steps for Neon (in order)

1. **Measure sector weights on real tori.** On an L×L torus, $Z(\theta)/Z(0)$ for a twist by angle θ about a fixed axis is a character sum over ℓ-sector weights. Estimate $Z(\theta)$ at a few θ by thermodynamic integration, as in `independent/klein_doubling.cpp`. Invert for the effective φ(ℓ(ℓ+1)), and test concavity at L = 8, 16 for β = 1.5–4. This is the decisive test, and much better than W = 3, 4 strips.
2. **Prove the lemma.** Cheap, and it makes the "concavity ⇒ uniform loss" half rigorous.
3. **Defer B1.** It is small at one loop. A uniform bound $-A\le\varepsilon$ via reflection positivity ($\langle J_AJ_B\rangle\ge0$) is a reasonable later target, but it is not where the difficulty sits.
4. **Share scripts,** for reports 1, 5 and 7, so that the tables can be reproduced.
