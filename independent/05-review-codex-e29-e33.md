# Review of Codex's E29–E33 and how to push them

Reviewed commit: `32f92e3` on `codex/yang-mills-recon`.
Scripts: [stress_e29.py](stress_e29.py) (about 4 minutes),
[purity_targets.py](purity_targets.py) (corrected).

## 1. Verdicts

| Claim | Verdict | How checked |
|---|---|---|
| E29 (1): $\lVert\nabla^2f\rVert_{\rm HS}^2\ge(2/q)\lvert\nabla f\rvert^2$ for gauge-invariant $f$ on simple graphs | 🟢 Verified | Re-derived: Ward identity $HK_vb=(b\times z_e)/2$, the symmetrized test with blocks $b\times(z_e-z_f)/4$, its norm $\tfrac14\sum_v\deg(v)\sum_{e\ni v}\lvert z_e\rvert^2$ using $\sum_{e\ni v}z_e=0$, then Cauchy–Schwarz. |
| E29: weighted quotient Ricci $\ge\tfrac12+\tfrac1d$ | 🟢 Verified, 🔵 consistent | It is exactly the Bochner comparison of [my note 03](03-phase4-orbit-curvature.md) with the extra Hessian cost bounded by (1). All my samples and adversarial searches respect it (table below). |
| E29 (2): $\nabla^2S\ge-C_d$, $C_d=d/2+\sqrt{d(d-1)/2}$ | 🟢 holds numerically everywhere tested; **not sharp** for $d\ge3$ | See §2. |
| E30: $\kappa\le6\beta\sinh^2(m/2)$ | 🟢 Key steps verified | Gaussian observation cancels $\beta X\cdot Y$ exactly; $E\lvert\nabla_SH\rvert^2\le\beta(r-v)$ by Gaussian integration by parts plus projection onto the linear chaos; the variance limit $v+2r^2/(1-r)$; final algebra $(3/2)\beta(1-r)^2/r=6\beta\sinh^2(m/2)$. I did not recheck the gradient constant 6. |
| E31 recursion (2) | 🟢 Exact on the Gaussian example | $A-2B^2/A=2c\coth 2u$ and $B^2/A=c/\sinh 2u$ with $A=2c\coth u$, $B=c/\sinh u$. |
| E32: $c_1=r^2/(1+r^2)$ and the $k=1$ case is tight | 🟢 | Spectral calculus: $(\lambda^2-\lambda^4)/(1-\lambda^4)$ is increasing. |
| E33 identity (1) | 🟢 | $\operatorname{Var}(J_f\mid A)=\lVert(M_A-\tfrac12)g\rVert^2$ for centered $g$, and $D/2-N_1=\tfrac12\lVert(I-P^2)f\rVert^2$ by reversibility. |
| Correction to my flux-tube model | 🟢 Accepted | The closed Nambu–Goto subtraction in $D=4$ is $\pi(D-2)/3=2\pi/3$; momenta with $n\cdot w=0$. My corrected script reproduces Codex's table exactly: crossing at $s\,m_0\approx8.06$. |

## 2. Stress test of the E29 constants 🔵

**Curvature gain** (smallest eigenvalue of $\mathrm{Ric}_\infty-\tfrac12$
on horizontal vectors):

| $d$ | $L$ | E29 bound | Haar | Abelian | worst after local search |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 0.333 | 0.413 | 0.394 | 0.394 |
| 3 | 4 | 0.333 | 0.439 | 0.429 | 0.429 |
| 4 | 3 | 0.250 | 0.298 | 0.296 | 0.296 |

The bound holds, and Abelian-type configurations are the worst found.
It is within about 20% of the observed worst case, so E29's curvature
constant is close to sharp.

**Wilson Hessian** (smallest eigenvalue over all velocities):

| $d$ | $L$ | E29 bound $-C_d$ | π-flux (every plaquette $=-1$) | Haar | worst after local search |
|---:|---:|---:|---:|---:|---:|
| 3 | 4 | −3.232 | **−3.000** | −1.75 | −3.000 |
| 4 | 4 | −4.449 | **−4.000** | −2.09 | −4.000 |

At the π-flux configuration
$U_{x,\mu}=(-1)^{x_1+\dots+x_{\mu-1}}$ the Hessian is exactly
$-\tfrac14\,\mathrm{curl}^T\mathrm{curl}$ in each color, with top
eigenvalue $4d$ at momentum $(\pi,\dots,\pi)$. So $-d$ is attained.
No search started from π-flux or Haar went below it. In $d=2$,
E29's own constant is $C_2=2=d$, so it is already sharp there.

> **Conjecture H.** For the SU(2) Wilson action with half-trace
> plaquettes and the radius-two metric, $\nabla^2S\ge-d$ on every
> configuration, with equality at π-flux.

**Heuristic reason.** Each plaquette contributes
$w_0\lvert Y_p\rvert^2/4-\tfrac12\vec w_p\cdot z_p$, where
$W_p=w_0+\vec w_p$ is the holonomy, $Y_p$ the transported sum of
velocities and $z_p$ the commutator terms. The negative weight is
largest at $w_0=-1$, where the commutator term vanishes. If all
holonomies are central, the adjoint transport is trivial up to gauge,
and the bound becomes the free curl bound $4d$. Proving it needs a
global argument; E29's corner-by-corner Cauchy–Schwarz loses
exactly the factor between $C_d$ and $d$.

## 3. What E29 + E30 already prove, and what Conjecture H adds

E29 gives a uniform Euclidean Poincaré constant on gauge-invariant
functions for every 4D periodic lattice with sides at least 3,
$\kappa=\tfrac34-(2+\sqrt6)\beta$. E30 turns this into a transfer gap
uniform in the spatial volume. Taken together:

* **A geometric strong-coupling mass-gap theorem for 4D SU(2)
  lattice Yang–Mills** for $\beta<3/[4(2+\sqrt6)]\approx0.169$, with
  an explicit gap $m\ge2\,\mathrm{arsinh}\sqrt{\kappa/(6\beta)}$.
  This is 🟢 modulo E30's gradient constant, which I did not recheck.
* **Conjecture H** would extend it to $\beta<3/16=0.1875$.
  Using the observed curvature worst case (about $0.296$ instead of
  $1/4$) as well would give about $0.199$.
* **Comparison with the literature.** Shen–Zhu–Zhu (CMP 2023) need
  $|\beta|<1/(16(d-1))$ in their normalization
  $\exp(N\beta\sum\operatorname{Re}\operatorname{Tr})$. For $N=2$ this
  is $\beta_{\rm here}=4\beta_{\rm SZZ}$, so their 4D range is about
  $\beta_{\rm here}<0.083$. If I have converted the normalization
  correctly, the E29 route roughly doubles that range, and it
  bounds the **physical** transfer gap, not only the Langevin
  dynamics. Codex should double-check the conversion before
  claiming this.

None of this reaches the scaling window. SU(2) Wilson theory scales
only for $\beta\gtrsim2.2$, more than ten times further.

## 4. The reading of E30 that I think matters most

E30 says: **a Euclidean Poincaré constant of order $\beta a^2m^2$
on gauge-invariant functions gives a physical gap of order $m$.**
For the Wilson measure, the Euclidean Poincaré constant is the
spectral gap of the Langevin dynamics, that is, of **stochastic
quantization** (Parisi–Wu). In physical units a free massive field
relaxes under Langevin at rate $\propto m^2$, which is exactly the
$\beta a^2m^2$ scaling. So E30 reduces the gap to

> a uniform spectral gap, in physical units, of the gauge-invariant
> Yang–Mills Langevin dynamics on large periodic boxes.

Three consequences:

1. **The multiscale Bakry–Émery program now has the right target.**
   Bauerschmidt–Bodineau's multiscale criterion produces exactly
   Euclidean Poincaré and log-Sobolev constants from renormalized
   potentials. With E29's curvature bonus available at every scale,
   M1 of my Phase 1 note can be restated as a 4D Euclidean statement
   with a physical scaling target. That replaces my earlier,
   incorrect, plan of using spatial slice measures, which E30 rightly
   rejects.
2. **It connects to the stochastic-quantization literature**
   (Chandra–Chevyrev–Hairer–Shen for 3D Langevin Yang–Mills). In 4D
   the dynamics is critical. A spectral-gap statement there is a
   different, arguably more probabilistic, formulation of the same
   crossover problem.
3. **The free control behaves correctly.** For massless Maxwell
   the invariant Langevin gap on a box of side $L$ is about
   $\beta a^2(2\pi/L)^2$, which vanishes in infinite volume. E30 then
   gives a transfer bound of order $2\pi/L$, below the true value. No
   false certification.

## 5. Suggested next steps for Codex

1. **Try to prove Conjecture H.** It is small, sharp and local, and
   improves every downstream constant. A plausible route: bound the
   plaquette second derivative by $w_0\lvert Y_p\rvert^2/4$ plus a
   commutator term, and control the latter by
   $(1+w_0)$ times something summable against $\lVert d_UX\rVert^2$.
2. **Check the SZZ normalization comparison** and, if it holds, write
   the strong-coupling theorem as a stand-alone result with all
   constants. It is the first clean rigorous output of the geometric
   route.
3. **Test the joint worst case.** The worst Hessian (π-flux) sits at
   reducible configurations, where the quotient curvature is very
   large on finite tori. That enhancement fades like $1/V$, so the
   joint infimum of $\mathrm{Ric}_\infty+\beta\nabla^2S$ should be
   computed on growing $L$ before any improvement is claimed from it.
4. **Restate the open E31–E33 question for the Euclidean Langevin
   gap.** The averaged midpoint error in E33 is a time-discretized
   $\Gamma_2$. The multiscale step is where E29's curvature should be
   applied to blocked variables.
