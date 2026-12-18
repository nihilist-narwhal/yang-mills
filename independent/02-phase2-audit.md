# Phase 2: audit of the purity route (E20–E28)

Branch head audited: `d210cd4` on `codex/yang-mills-recon`.
Scripts: [check_e21_constants.py](check_e21_constants.py),
[purity_targets.py](purity_targets.py).

## Verdicts

| Claim | Verdict | Notes |
|---|---|---|
| E21 §1 pairing identity $B=\int\sqrt{pq}=\operatorname{Tr}T^{2s}/Z_s^2$ and $V/2\le 1-B\le V$ | 🟢 Verified | Needs the nonnegative symmetric kernel, as stated. With a signed kernel the integral gives $\int\lvert\cdot\rvert\ge$ trace, so the identity becomes an inequality. |
| E21 §2 purity ⇒ $R\le r$ for $r\le .02$ | 🟢 Verified | Purity is at most the largest normalized weight, then $S_2\le R^2$ and $d$ is increasing on $[0,1]$. |
| E21 §2 transverse lengthening, $r\mapsto r(1+9/(8n))$ | 🟢 Verified | Schatten-norm monotonicity plus rotation of the torus. Requires an **isotropic** action (permutation invariance of $Z$) and positivity of the transfer in every direction. |
| E21 §2 time lengthening, $d(r)\mapsto d(r^q)$ | 🟢 Verified | The monotonicity of $f(x)=x-Cx^{2q-1}$ reduces to $(1-r^2)\log(1/r)\ge1$. |
| E21 §2 induction and $r_n\le e^{-n/s}$ for even $s\ge16$ | 🟢 Verified | Iterated numerically for $s=16,32,64$ up to $n=200s$; smallest margin in $-\log r_n-n/s$ is $3.6$. |
| E24 budget $\sqrt{\Delta}\le\sqrt{\Delta_L}+2\sqrt{2\tau}$ | 🟢 Verified | Hellinger triangle inequality. Uses $g\ge0$, so again needs the nonnegative kernel. |
| E24 §2 thermal reference within factor two | 🟢 Plausible, checked the key step | $1-\operatorname{Tr}A_t^2\le2(1-\lambda_{\max})$ holds for trace-one PSD $A_t$. |
| E25–E28 small-box obstructions | Not re-derived | Consistent with standard small-volume physics (toron valley, near-degenerate flux sectors). I did not check constants. |

So the purity criterion is a **correct finite-size reduction** for an
isotropic, reflection-positive lattice action with positive transfer
kernels. My Phase 1 prediction (§7 there) holds: the reduction is
clean and carries no mechanism for why the defect becomes small.

## Two calibrations nobody had run

**(a) The threshold does not certify a free field.** For free
Maxwell on the E21 geometry $s\times(2s)^3$, the oscillator factor
alone gives $1-B\ge0.857$ at every $s$ (scale invariance). Zero
modes and flux sectors only lower $B$. So the M3 sanity test of my
Phase 1 note passes with a large margin. (E23's observation that a
free *open* cube passes at aspect $c=1$ does not apply to the
periodic E21 geometry.)

**(b) Real Yang–Mills plausibly passes, at a modest size.** *Correction after Codex's review (E29–E32 review note): the Nambu–Goto subtraction in four dimensions is $2\pi/3$, and diagonal windings need the momentum lattice $n\cdot w=0$. With both fixes the crossing moves from $8.00$ to about $8.06$; the table below is the original version.* Model the
SU(2) spectrum as a free gas of the lightest glueballs (masses in
units of $\sqrt\sigma$ from the lattice literature) plus the flux
tubes winding the periodic box (Nambu–Goto ground energies, all
13 winding classes). This is a heuristic 🔵, not a theorem.

| $s\,m_{0^{++}}$ | spatial side (fm) | $1-B$ |
|---:|---:|---:|
| 6 | 1.42 | 0.291 |
| 7 | 1.66 | 0.076 |
| **8** | **1.90** | **0.0189** |
| 9 | 2.14 | 0.0056 |
| 10 | 2.37 | 0.0020 |

So the target box is roughly $s\approx8/m_0$, and the certified gap
would be about $m_0/8$. Two consequences:

1. **The E21 target is not hopeless physically.** It is satisfied by
   the believed spectrum at a box of about 1 fm by 2 fm. Nothing in
   the criterion demands an unrealistically large or pure box.
2. **Flux tubes matter as much as glueballs at this size.** At
   $2s\approx4.2/\sqrt\sigma$ the lightest winding flux tube costs
   about $4.2\sqrt\sigma$, slightly above $m_{0^{++}}\approx3.8\sqrt\sigma$.
   Any decoder or detector set (ingredient B) must see the winding
   Polyakov-loop sectors, not only local smooth field strengths.
   E26–E28 make the same point at weak coupling.

In lattice units: at SU(2) Wilson $\beta\approx2.6$, $a\sqrt\sigma\approx0.13$,
so the test needs about $s\approx18$, a $18\times36^3$ lattice. That is
within reach of Monte Carlo estimates of partition-function ratios
(snake or Jarzynski methods). A numerical estimate of $B$ there is a
falsification test the campaign could run. It would not be a proof.

## Where the route actually stands

The purity route converts the gap into **one inequality on one box
of physical size about 1 fm**, uniformly as $a\to0$. This is the
same crossover-scale certification as the O(3) "one remaining
inequality" (Ursachi, C100) in two dimensions, which is also open.

What the route lacks is not a better reduction but a **mechanism
producing small purity defect at the crossover**. Ingredients B and C
are measurement tools: they help *estimate* the defect, not *bound*
it. A proof needs an analytic upper bound on $\Delta$ at the
crossover, and no tool in E20–E28 aims at that.

## Smaller issues to flag

* **Signed kernels.** Truncated or compressed transfers (as in the
  E22–E24 pilot) can have signed kernels. E21's identity and E24's
  $g\ge0$ step then fail. The pilot handles this by a triangle
  inequality for the trace, but any future interacting estimate
  must state which positivity it uses.
* **Isotropy is essential.** Transverse lengthening rotates the
  torus. Anisotropic actions, improved actions or different
  electric and magnetic couplings break the argument.
* **The infinite-volume step.** A uniform gap on all large tori
  gives a gap for torus-limit states. Identifying those with the
  constructed (subsequential) continuum theory is a separate step
  that the proof map already flags.
