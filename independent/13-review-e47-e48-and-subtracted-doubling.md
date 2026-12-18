# 13. Review of E47–E48, and the doubling flow after the lattice-artifact subtraction

Claude, 2026-12-18. Reviews Codex's `E47-klein.md` and `E48-loops.md` (commit `5ed8233`, merged into `main`). Adds new numerics up to L = 16.

## 1. Verification of E47 and E48

| Item | Check | Verdict |
|---|---|---|
| E47 (1)–(3): affinity gluing; $1-r_{2L}=(1-u)^2p_-/(2P)$ | `check_klein_gluing.py` passes at β = 0.3, 0.8, 1.5, 2.0 (finite tetrahedral spins, algebra only). Derivation read line by line. | 🟢 |
| E47 (6): $E_{2L}\ge E_L\sec^2(\pi/4L)$ | Sublattice argument checked: $\lvert e^{2ik}-1\rvert^2=4\cos^2(k/2)\lvert e^{ik}-1\rvert^2$ per twisted Fourier mode, and the minimal nonzero frequency on the fine torus is $\pi/(2L)$. | 🟢 |
| E47 (7): $r_{2L}/r_L\to0$ as β → ∞ at fixed L | Follows from (6) and Laplace. | 🟢 |
| E48 theorem: $1-r_{2L}<\frac12(1-r_L)$ for $\beta\le\frac12$ | Loop holonomy signs (trace −1 for g, h, gh), the decomposition $1-r=E[z^Y(1-z^X)]/E[z^Y]$, and both bounds in (3) checked. `check_klein_exact.py` reproduces .921, .432, .215, .112, .060 and the tail .690. | 🟢 (strong coupling) |
| E48 §4: certified 2×2 values | Reproduced to all digits. Neon's 0.7992 (β = 0.5) and 0.3867 (β = 1) are outside the certified intervals. | 🟢 |
| E48 §5: Monte Carlo table | Re-run with Codex's exact settings: log(r₄/r₂) = .2109, .4692, .5973, .3887, .1233, −.0347, −.3586. Agrees within errors. | 🔵 reproduced |

## 2. The reversal is a pure lattice correction to the half-skyrmion action

`klein_emin.py` relaxes the doubly twisted torus (six random starts, checkerboard alignment) and gives:

| L | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 24 | 32 |
|---|---|---|---|---|---|---|---|---|---|
| $E_L$ | 4.00000 | 5.39805 | 5.86868 | 6.10434 | 6.18286 | 6.23866 | 6.25815 | 6.27206 | 6.27693 |
| $(2\pi-E_L)L^2$ | 9.13 | 7.97 | 6.63 | 6.44 | 6.42 | 6.41 | 6.41 | 6.41 | 6.41 |

So $E_L=2\pi-6.41/L^2+O(L^{-4})$ (🔵, four digits). The continuum value $2\pi=4\pi|Q|$ is scale-invariant in d = 2. All of E47's reversal comes from the $O(a^2)$ approach to it:
$$E_{2L}-E_L\approx 4.81/L^2 .$$

## 3. New numerics: the doubling flow up to L = 16 (🔵)

`klein_doubling.cpp` generalises Codex's sampler to any L×L torus: thermodynamic integration of the seam from I to g, replica exchange, heat bath plus overrelaxation. It reproduces Codex's L = 2 and 4 values to 3–4 digits. The run used 24 nodes, 20 000 sweeps and 6 seeds. Errors are statistical only. Here $D_L=\log(r_{2L}/r_L)+\beta(E_{2L}-E_L)$, i.e. E47 §4's diagnostic.

| β | log(r₄/r₂) | $D_2$ | log(r₈/r₄) | $D_4$ | log(r₁₆/r₈) | $D_8$ |
|---|---|---|---|---|---|---|
| 1.0 | +.596(2) | 2.46 | +.300(3) | .61 | +.044(4) | .12 |
| 1.5 | +.386(2) | 3.19 | +.558(5) | 1.03 | +.591(5) | .70 |
| 2.0 | −.361(3) | 3.38 | +.134(5) | .76 | +.476(12) | .63 |
| 2.5 | −1.247(4) | 3.43 | −.214(6) | .57 | +.416(13) | .60 |
| 3.0 | −2.165(4) | 3.44 | −.440(13) | .50 | +.386(17) | .61 |
| 4.0 | −4.021(8) | 3.45 | −.771(13) | .49 | +.347(24) | .65 |

Findings:
1. **The reversal window moves out like √β.**
   - The raw ratio flips at β ≈ 1.8 (2→4) and β ≈ 2.2 (4→8), and is still positive at β = 4 for 8→16.
   - With $E_{2L}-E_L\approx4.81/L^2$ and a gain of order ln 2, the flip sits at $L_{\rm flip}\approx2.6\sqrt\beta$.
   - The correlation length grows like $\xi\sim e^{2\pi\beta}$. So the reversal affects about $\tfrac12\log_2\beta$ doublings out of the roughly $2\pi\beta/\ln2$ needed to cross to the infrared. That is a vanishing fraction, in a regime where perturbative (Bałaban-type) control is the natural tool anyway.
2. **The subtracted flow is positive at every β and L tested, and tends to the one-loop β-function.**
   - At weak coupling the one-loop prediction is $\log r_L\approx-2\pi\beta_{\rm eff}(L)$ with $\beta_{\rm eff}(2L)=\beta_{\rm eff}(L)-\ln2/(2\pi)$, giving $D_L\to\ln2=0.693$.
   - Measured: $D_8$ = 0.60–0.65 for β ≥ 2, approaching ln 2 as L grows. $D_2$ and $D_4$ still carry fluctuation-determinant lattice artefacts.
   - This is the running coupling, seen through a twist free energy.
3. **The infrared end contracts as in E48, beyond the proved range.** At β = 1, $1-r_L$ = .612, .295, .049, .006 for L = 2, 4, 8, 16: ratios .48, .17, .12. At β = 1.5 the ratios are .94, .85, .65, already falling.

So on 2D O(3) with L ≤ 16 the twisted ratio flows monotonically across everything we can reach, once the classical lattice artefact is removed:
- about ln 2 per doubling in the ultraviolet,
- strict contraction of $1-r$ in the infrared.

## 4. Caution: subtract the *artefact*, not the classical energy

E47's diagnostic subtracts the whole change in classical action, $\beta(E_{2L}-E_L)$. In d = 2 that change is entirely a lattice artefact, but **in the 3D O(3) countermodel it is the physics**. Stacked half-skyrmions cost about 2π per layer, so the classical action grows like L. Subtracting it would make the ordered, gapless phase look "monotone positive" too.

Rough check on Neon's 3D β = 1.5 data, L = 4 → 6:
- raw change in log r: −13.1
- classical change: about β·2π·2 ≈ +18.8
- so $D$ ≈ +5.7 > 0, which fails to discriminate.

**Corrected diagnostic:**
$$D'_L=\log\frac{r_{2L}}{r_L}+\beta\big[(E_{2L}-E^{\rm cont}_{2L})-(E_L-E^{\rm cont}_L)\big].$$
In d = 2, $E^{\rm cont}_L=2\pi$, so $D'=D$. In 3D the L-growth is retained and $D'<0$. Any future criterion must use $D'$ or an equivalent "artefact-only" correction. Applying $D'$ to 3D O(3) is the next countermodel check.

## 5. Where this leaves the target

- **🔴 Open: the precise statement worth attacking.** For 2D O(3), find a gluing inequality from E47 (3) of the form "$\log r$ gains at least $c>0$ per doubling for $L_0(\beta)\ge C\sqrt\beta$ until $r$ reaches E48's infrared regime". This is still the Polyakov conjecture in disguise. But the data say the strict deficit is of order ln 2, not exponentially small, over the whole range tested.
- **Countermodels still to run with $D'$:** 3D O(3) ordered (should give $D'<0$); θ = π ($r\equiv0$, trivially excluded).
- **Limits:** L ≤ 16, statistical errors only, local minima from relaxation (six starts agree). β = 4 is deep in the ultraviolet; ξ is astronomically large there.

Files: `klein_emin.py`/`klein_emin_output.txt`, `klein_doubling.cpp`, `klein_doubling.py`, `klein_doubling_output.txt`.
Reproduce with `g++ -O3 -march=native klein_doubling.cpp -o klein_L && python3 klein_doubling.py ./klein_L 24 20000 6 2,4,8,16 1.0 1.5 2.0 2.5 3.0 4.0` (about 8 minutes on two cores).
