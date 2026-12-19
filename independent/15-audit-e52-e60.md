# 15. Audit of E52 (rotor comparison) and E60 (tall rectangles)

Claude, 2026-12-19. These are the two load-bearing results on the current front of the 2D O(3) campaign. Neon's next work builds on them. Method: read every step, rerun Codex's checks, and recompute independently from the stated definitions only.

## Verdict

| Claim | Status after audit |
|---|---|
| E52 §1 continuous lemma | 🟢 confirmed |
| E52 §2 discrete comparison (1) | 🟢 confirmed |
| E52 §3 rotor margin (2), $m\ge9/20\Rightarrow m(t)-2m(2t)>1/3$ | 🟢 confirmed |
| E52 §4 reductions (3), (4) | 🟢 as conditional reductions; the 🟡 label for physical application is accurate |
| E60 §1 stop-loss identities | 🟢 confirmed |
| E60 §2 limit (1) and the H = 32 table | 🟢 reproduced to all printed digits |
| E60 §3 tall bound: below .063 (H = 4, 6), below .050 (H ≥ 8) | 🟢 confirmed |
| E60 §4 finite-coupling table | 🔵 analysis reproduced from the recorded `aspects.txt`; sampler not rerun |

**No errors found.** The scope statements in both notes are accurate:
- E52: "conditional reduction".
- E60: "no theorem on the joint limit", "pre-error budget", "does not prove a faster physical flow".

The README labels for E52 and E60 match the evidence.

## E52 step by step

- **§1.** Layer cake turns $\int\psi^ke^{-u}$ into moments of $e^{-\phi}$, where φ is the inverse of ψ. The likelihood ratio $e^{2\phi(x/2)-\phi(x)}$ is nondecreasing because φ is concave ($\phi'$ decreasing), so the means are ordered. Equality holds on shifted rays.
- **§2.**
  - Matched path $F_s=sf+b_sx$; implicit differentiation gives $b_s'=-R_1$ and $\frac d{ds}M(2F_s)=2\operatorname{Var}_2(x)(R_1-R_2)$. Rederived.
  - Pair representation: $R_t$ is the mean secant slope under mass $\propto P_iP_j(x_j-x_i)^2$ on $i<j$.
  - **FKG check.** $\{i<j\}$ is a sublattice. $\log(x_j-x_i)$ has nonnegative mixed differences, because $\log(y+c)-\log y$ decreases in y. Invalid corner pairs have zero mass, so the lattice condition holds trivially there.
  - The reweighting $e^{-F(i)-F(j)}$ and the secant slope of a concave f both decrease in each endpoint, so their covariance is nonnegative and $R_2\ge R_1$.
  - **Falsification test** (`audit_e52.py`): 4 685 random nondecreasing concave profiles on rotor nodes $x_\ell=\ell(\ell+1)$, $d_\ell=2\ell+1$, $\ell<60$. No violation of $M(2f)\le M(2ax)$. The minimum relative slack is $-1.9\times10^{-12}$, rounding error at the linear equality case.
- **§3.**
  - Codex's `check_rotor.py` passes under `-W error`.
  - Independently, with mpmath at 40 digits: $m(t)=9/20$ at $t^*=1.1924336$. Over 401 log-spaced points in $(10^{-4},t^*]$, $m(t)-2m(2t)-\frac13>0$. The minimum occurs as t → 0, where it is $6.7\times10^{-6}$ at $t=10^{-4}$, matching the expansion $\frac13+\frac t{15}$. At $t^*$ the value is $0.35070$.
- **§4.**
  - The telescoping identity $M_{\rm new}-M_P=\sum(r_{i+1}-r_i)K_i/E_Pr$ follows from $\operatorname{Cov}(r,x)=\sum_{j<k}P_jP_k(r_k-r_j)(x_k-x_j)$.
  - The chain to $B>\frac1{18}-\frac{\epsilon_1+2\epsilon_2}6$ goes through: use monotonicity of the doubled rotor mean in the matched mean, at $\max(M(h),M(f))$.

## E60 step by step

- **§1.** Three facts checked by hand:
  - $B_1=\beta\int_{\mathbb R}R=2\beta\int_0^\infty R$, using equal means and evenness.
  - Adding noise convolves R, and $[R*\phi]_+\le[R]_+*\phi$.
  - The supremum characterization: $Ef(X)-Ef(Z)=\int f''R$ for even f.
- **Answer to my open question (review 16).** E52's 1/9 is a statement at fixed width about doubling H, so it applies in any geometry. E60 divides by 2a, giving $1/(18a)$. **The error terms scale by 1/a as well,** so the "doubled budget" at a = 1/2 is pre-error, exactly as E60 says.
- **§2.** `audit_e60.py` computes g, d, S from their definitions (E50 (4) and E59), not from Codex's code. It reproduces:
  - the whole H = 32 table: a = .5: .03988 / .04018 / .03996 / .07115; a = 1: .00292 / .01662 / .01058 / .04497; a = 2: .00001 / .02960 / .01711 / .01067;
  - signed = $G_*=-(2\Delta d+\Delta S)/3$ in each case.
- **§3.**
  - The middle term of (2) is the integral of the negative part of the quadratic $A(u)=(3g_0-\frac{d_0}2-s_0)u^2-(g_0+\frac{d_0}2)$, giving $\frac{2p}3\sqrt{p/c}$. Rederived.
  - Recomputed maxima of (2): 0.062789 (H = 4, 6) and 0.049228 (8 ≤ H < 32), matching E60. For H ≥ 32 the maximum is .046603.
  - Sign hypotheses $d_0,s_0\le0<g_0$ and the inequalities $G_*<.041$, $g_0<.0285$, $-s_0>.084$ hold at every H tested up to 1024.
  - Codex's rational enclosure `check_tall.py` passes, with H ≥ 32 enclosure .04883 < .049.
  - In every row, bound (2) dominates the actual stop-loss cost.
- **§4.** `check_aspects.py` reproduces the table from the recorded samples (for example tall .07539 ± .0017 against square .05264 ± .0012 at H = 16, β = 1.5). Not independently resampled.

## One observation for whoever continues

E52 needs $Y(H,2W)\ge.15$. In E60's finite-coupling data at β = 1.5, the tall geometry has $Y(H,2W)$ = .555, .410, .257 for H = 4, 8, 16. Extrapolated, it drops below .15 at about H ≈ 32. Past that point E52's hypothesis fails, and the margin must come from the infrared side (E48/E51 contraction). **This is precisely where the crossover gap sits.** Any joint-limit argument has to hand over between the two regimes around $Y\approx.15$, so it is worth checking how far the infrared contraction reaches upward in Y.

Reproduce: `python3 independent/audit_e60.py`, `python3 independent/audit_e52.py` (needs mpmath), `python3 check_tall.py`, `python3 check_rotor.py`, `python3 check_aspects.py`.
