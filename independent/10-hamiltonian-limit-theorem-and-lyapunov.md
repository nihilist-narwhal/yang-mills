# The Hamiltonian limit of E41, and a Lyapunov route to the vacuum Poincaré inequality

Follows [note 09](09-e41-barriers-and-the-hamiltonian-limit.md).
Script: [lyapunov_rotor.py](lyapunov_rotor.py), [output](lyapunov_rotor_output.txt).

---

## Part A. Theorem: E41 is asymptotically exact as the time step shrinks

**Setting.** $\mathbb T^n=(\mathbb R/2\pi\mathbb Z)^n$ with the flat metric, $V$ smooth,
$k>0$, and $H=-\tfrac1{2k}\Delta+V$ with ground state $\psi_0>0$ and gap $E$.
For $\epsilon\in(0,1]$ let
$$
T_\epsilon(x,y)=e^{-\epsilon V(x)/2}\prod_{i=1}^n e^{(k/\epsilon)(\cos(x_i-y_i)-1)}\,e^{-\epsilon V(y)/2},
$$
the Wilson-type transfer with kinetic coupling $\beta_t=k/\epsilon$ and $\ell=1$. Let
$\psi_\epsilon$ be its positive top eigenfunction, $r_\epsilon=e^{-m_\epsilon}$ its top
nonvacuum ratio, and $\lambda_+(\epsilon)$ E41's symmetric pair constant for
$p_\epsilon\propto\psi_\epsilon(x)T_\epsilon(x,y)\psi_\epsilon(y)$ with energy
$\lvert\nabla_xH\rvert^2+\lvert\nabla_yH\rvert^2$.

**Assumption (A).** $m_\epsilon/\epsilon\to E$, and $\psi_\epsilon\to\psi_0$ in $C^3$ after
normalization. These are Trotter–Chernoff-type approximation statements
for this kernel family. I use them as inputs and have not proved them.

**Theorem.** Under (A),
$$
\lambda_+(\epsilon)\to kE=\tfrac12\kappa(\psi_0^2),\qquad
\frac{\lambda_+(\epsilon)}{\beta_t(e^{m_\epsilon}-1)}\to1 ,
$$
where $\kappa(\psi_0^2)=\inf_f E_{\psi_0^2}\lvert\nabla f\rvert^2/\operatorname{Var}_{\psi_0^2}f$. The
lower bound holds for **all** pair functions, symmetric or not.

**Proof.**

*Upper bound.* By E41 (1), $\lambda_+\le\beta_t(e^{m_\epsilon}-1)=(k/\epsilon)(e^{m_\epsilon}-1)\to kE$.
By the ground-state transform, $\langle f\psi_0,(H-E_0)f\psi_0\rangle=\tfrac1{2k}\int\psi_0^2\lvert\nabla f\rvert^2$,
so $E=\kappa(\psi_0^2)/(2k)$.

*Coordinates.* For $(x,y)$ choose $v=y-x\in(-\pi,\pi]^n$ and $u=x+v/2$. This is
a bijection (up to a null set) with constant Jacobian. Writing
$H(x,y)=G(u,v)$,
$$
\lvert\nabla_xH\rvert^2+\lvert\nabla_yH\rvert^2=\tfrac12\lvert\nabla_uG\rvert^2+2\lvert\nabla_vG\rvert^2 .
$$
The kinetic factor depends on $v$ only, so the conditional law of $v$ given
$u$ is $K(v)a_u(v)$ up to normalization, with
$a_u(v)=\prod_\pm\psi_\epsilon(u\pm v/2)e^{-\epsilon V(u\pm v/2)/2}$.

*Fiber step.* By (A), $a_u$ is bounded above and below uniformly. By
Holley–Stroock, tensorization, and the one-dimensional von Mises law on
$(-\pi,\pi)$ with Neumann ends (Muckenhoupt criterion), the fiber
Poincaré constant is at least $ck/\epsilon$. Hence
$E\operatorname{Var}(G\mid U)\le(C\epsilon/k)\,E\lvert\nabla_vG\rvert^2$.

*Mean step.* Let $h(u)=E[G\mid U=u]$. Then
$\nabla h=E[\nabla_uG\mid u]+\operatorname{Cov}(G,s_u(V)\mid u)$ with the centered score
$s_u(v)=\nabla_u\log a_u(v)-E[\cdot\mid u]$. The $\pm v/2$ terms cancel to first
order, so $\lvert s_u(v)\rvert\le C(\lvert v\rvert^2+\epsilon)$ by (A). Since
$E[\lvert v\rvert^4\mid u]=O((\epsilon/k)^2)$,
$$
\lvert\operatorname{Cov}\rvert\le C(\epsilon/k)\sqrt{\operatorname{Var}(G\mid u)} .
$$
The marginal of $u$ converges uniformly in ratio to $\psi_0^2$, so its
Poincaré constant $\kappa_q\to\kappa(\psi_0^2)$ (Holley–Stroock both ways).

*Combination.* For any $\delta>0$,
$$
\operatorname{Var}G\le\frac{1+\delta}{\kappa_q}E\lvert\nabla_uG\rvert^2
+\Big[1+\frac{(1+\delta^{-1})C^2\epsilon^2}{k^2\kappa_q}\Big]\frac{C\epsilon}kE\lvert\nabla_vG\rvert^2 .
$$
For small $\epsilon$ both coefficients are at most $2(1+\delta)/\kappa_q$ times
the corresponding energy weights $\tfrac12$ and $2$. Hence
$\lambda_+\ge\kappa_q/(2(1+\delta))$, and $\liminf\lambda_+\ge\tfrac12\kappa(\psi_0^2)=kE$. ∎

**Status.** 🟢 conditional on (A). Numerically confirmed in note 09: the
ratio rises to 0.95 and 0.80, with both sides approaching the continuum gap.

**Reading.** E41 is a discrete-time Doob identity. The only way it loses
is the coarse-step mechanism of note 09, where one step jumps a barrier.

---

## Part B. A Lyapunov route that needs only the potential

### B1. An exact drift identity 🟢

For the ground-state (Doob) generator $Lf=\Delta f+2\nabla\log\psi\cdot\nabla f$ of
$H=-\tfrac1{2k}\Delta+V$ and any smooth $\phi$,
$$
\boxed{\ L\Big(\frac{e^{\phi}}{\psi}\Big)=\frac{e^{\phi}}{\psi}\Big(\Delta\phi+\lvert\nabla\phi\rvert^2-2k(V-E_0)\Big).\ }
$$
Indeed $L(g/\psi)=(\Delta g-g\,\Delta\psi/\psi)/\psi$, and $\Delta\psi/\psi=2k(V-E_0)$ by the
Schrödinger equation. So the drift condition $LU\le-\theta U$ for
$U=e^\phi/\psi$ is an **Agmon-type inequality on the known potential**:
$$
2k(V-E_0)\ge\theta+\Delta\phi+\lvert\nabla\phi\rvert^2 .
$$
The unknown vacuum enters only through $U\ge1$ and the size of $U$ on the
good set, a Harnack-type ratio $\max\psi/\min_C\psi$.

### B2. The Bakry–Barthe–Cattiaux–Guillin bound 🟢

If $LU\le-\theta U+b\,\mathbf 1_C$ with $U\ge1$, and $\psi^2$ restricted to $C$ has
Poincaré constant $\kappa_C$, then $\kappa(\psi^2)\ge\theta\kappa_C/(\kappa_C+b)$. (Proof:
$\int(-LU/U)f^2\le\int\lvert\nabla f\rvert^2$, then split $f-c$ on $C$ and its complement.)

### B3. Rotor tests 🔵

$U=\max\psi/\psi$ (that is, $\phi=0$), $C=\{2(V-E_0)<\theta\}$, best $\theta$; exact
$\kappa=2(E_1-E_0)$.

| potential | $g$ | exact $\kappa$ | Lyapunov bound | fraction | pointwise curvature $\inf(-(\log\psi^2)'')$ |
|---|---:|---:|---:|---:|---:|
| $g(1-\cos x)$ | 2 / 8 / 32 | 2.55 / 5.39 / 11.06 | 1.09 / 2.28 / 4.64 | 0.43 / 0.42 / 0.42 | −13 / −58 / −245 |
| $g(1-\cos x)+0.35g\cos3x$ (two shallow wells at $x\approx\pm0.80$, central barrier $0.30g$, high outer barrier $1.6g$) | 2 / 8 / 32 | 1.81 / 1.88 / 0.714 | 0.86 / 0.99 / 0.42 | 0.47 / 0.53 / 0.59 | −10 / −45 / −188 |
| $g\cos2x$ (double well) | 2 / 8 / 32 | 0.12 / $1.4\cdot10^{-3}$ / $4.9\cdot10^{-8}$ | 0 | 0 | −11 / −53 / −234 |

**Lessons.**

1. **This is the right tool for E36's situation.** With strongly
   non-convex high-action regions, pointwise Bakry–Émery fails by two
   orders of magnitude, yet the Lyapunov bound keeps a fixed fraction
   (about 40–60%) of the exact constant, **uniformly in the coupling**.
   In the second row the low central barrier lies inside the good set,
   so the local Poincaré constant on $C$ accounts for it: the bound
   tracks the true constant even as tunneling starts to reduce it
   ($0.71$ at $g=32$).
2. **It refuses barriers that rise above the drift threshold.** On the
   symmetric double well the good set splits into two wells, the local
   Poincaré constant vanishes, and the bound is zero. A heuristic for Yang–Mills: a spatial slice has a single
   classical well, so this failure mode should not be the relevant one.

### B4. The obstacle in many dimensions, and the lemma it points to 🔴

With $U=e^\phi/\psi$ the drift is governed by the **global** quantity
$V-E_0$. For $N$ weakly coupled degrees of freedom that quantity is
extensive, and on the good set $U=\max\psi/\psi$ can be exponentially large
in $N$. So the bound is not volume-uniform as stated. This is clear
already for $N$ independent rotors, where the true constant does not
depend on $N$.

A volume-uniform version would need **block-local** Lyapunov functions.
For $U_B=e^{\phi_B}$ with $\phi_B$ local, the drift is
$$
LU_B=U_B\big(\Delta\phi_B+\lvert\nabla\phi_B\rvert^2+2\nabla\log\psi\cdot\nabla\phi_B\big),
$$
which needs **sign information on the vacuum score** $\nabla\log\psi$ locally.
For Yang–Mills the natural statement is:

> **Local drift lemma (target).** For each spatial block $B$ and its
> magnetic action $S_B$, on the set where $S_B$ exceeds a threshold
> of order one in block units,
> $$\nabla\log\psi_0\cdot\nabla S_B\le-c\,\beta\,\lvert\nabla S_B\rvert^2+C ,$$
> uniformly in the volume. In words: the vacuum density decreases along
> the magnetic gradient wherever a block carries large action.

This is what "$\psi_0\approx e^{-\beta S_{\rm eff}}$" should mean in a form
usable by the Lyapunov machinery. It is local and makes no convexity
claim, so it is consistent with E36. Together with E29/E34 curvature
on the good blocks, and a spatial-mixing step to combine blocks, it
would give the slice-marginal Poincaré inequality that E41's criterion
needs in the continuum regime.

A representation in the spirit of E36 §1 may help prove it. Since
$\psi=\lambda^{-1}T\psi$, the score $\nabla\log\psi(x)$ equals the conditional mean,
under the one-step transition from $x$, of the local kernel score
$\nabla_x\log T(x,Y)$. That score includes the magnetic term
$-\tfrac\beta2\nabla S_{\rm sp}(x)$, which has the right sign, plus an electric
term $\beta\,\nabla_x(x\cdot Y)$ whose conditional mean needs control.

## Status

| Claim | Status |
|---|---|
| Hamiltonian-limit theorem for E41 on tori | 🟢 conditional on (A) |
| Drift identity $L(e^\phi/\psi)$ | 🟢 |
| Lyapunov bound keeps a fixed fraction on non-convex single wells | 🔵 |
| Local drift lemma for Yang–Mills | 🔴 proposed target |
