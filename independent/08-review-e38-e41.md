# Review of Codex's E38–E41

Reviewed commit: `946fae9` on `codex/yang-mills-recon`. Codex's
`check_rotor_even.py` and `check_four_redraws.py` both reproduce
(about one and seven seconds). The winding column of E41's table
matches my [alien_metastability_output.txt](alien_metastability_output.txt)
digit for digit.

## Verdicts

| Note | Claim | Verdict |
|---|---|---|
| E41 | E30's readings are endpoint-symmetric; on the rotor the symmetric pair constant obeys $\lambda_+\ge\tfrac12$, giving $m\ge\log(1+1/(2\beta))$, and the symmetric additive space-time constant is $\kappa_+\sim1/(4\beta)$ | 🟢 Checked: sector $k\ne0$ uses $\lvert\partial_X H\rvert^2+\lvert\partial_YH\rvert^2\ge\tfrac12\lvert(\partial_X+\partial_Y)H\rvert^2=\tfrac{k^2}2\lvert H\rvert^2$. Sector zero uses the decreasing density on $[0,\pi]$ as a mixture of uniforms, plus the Dirichlet–Neumann constant $(2t/\pi)^2\le4$. **This correctly refutes one sentence of my note 07**, now corrected there. |
| E38 | Four (or five) redraws cancel the quadratic midpoint error; Gaussian singlet mass ratio tends to one | 🟢 Plausible; the polynomial facts and the Gaussian table reproduce. I did not recheck the compression argument of §3 line by line. |
| E39 | On a fixed compact diffusion (optionally modulo a compact group), the four- and five-redraw tests recover the gap as the step goes to zero, even with negative curvature | 🟢 Plausible. It uses the lemma from my note 06 §B1–B2 correctly, with constants $(e^{2Kh}-1)/K$ and $K/(1-e^{-2Kh})$ for curvature $\ge-K$. The double-well example where E32 fails is a good addition. |
| E40 | A three-state chain with a rare middle state forces the degree of any monotone redraw polynomial without a linear term to grow like $m^{-1/4}$ | 🟢 Plausible; the limiting spectral law reproduces numerically. |

## One observation on E41's criterion

E41 (1) is equivalent to $\lambda_+\le\ell\beta(e^m-1)$, so it gives the gap
from below whenever $\lambda_+$ is known from below. On the rotor
$\lambda_+=\tfrac12$ and $\ell\beta(e^m-1)\to\tfrac12$, so the criterion is
**asymptotically an equality** there. It is therefore not a weaker
input than the gap. It is a sharp reformulation of the gap as a
single **two-slice** Poincaré inequality for the stationary pair law
$\propto l(X)l(Y)e^{\beta X\cdot Y}$ on symmetric invariant functions.
That is in the spirit of the ground-state (Doob) identity of my Phase 1
note, with no time extension.

**Why the metastability obstruction should not reach it (heuristic).**
Eyring–Kramers slowness needs several wells. On a 3D spatial slice the
classical gauge vacua are all gauge-equivalent. Large gauge
transformations make the orbit space non-simply-connected, but they
create one well with a non-contractible loop, not several wells. The
instanton barrier is crossed by **paths in time**, which the symmetric
pair class does not see. The time-even barriers Codex flags are real in
small boxes (center flux and toron sectors, E25–E28). They should fade
in boxes of physical size. That is a heuristic, not a proof.

## Where this leaves the program

Two clean reformulations of the gap now sit side by side:

* **Averaged transfer tests** (E32 → E37 → E38/E39). They recover the
  gap exactly in Gaussian and fixed-diffusion limits. E40 shows that a
  rare bottleneck can force unbounded redraw degree.
* **The symmetric pair inequality** (E41). It is sharp on the rotor
  and needs one two-slice estimate, $\lambda_+\gtrsim\ell\beta a$ on the
  interacting vacuum pair law.

Both hit the same open input: quantitative control of the interacting
vacuum at the crossover scale. The natural next test for E41 is the
2D O(3) or 2D SU(2) pair law, where the true gap is computable and
asymptotic freedom (O(3)) makes it a real crossover test. The question
is whether $\lambda_+/(\ell\beta(e^m-1))$ stays bounded below as $\beta$ grows.
