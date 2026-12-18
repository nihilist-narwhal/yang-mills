# E41's pair criterion: lossy across barriers at coarse time steps, sharp in the Hamiltonian limit

Script: [e41_barrier.py](e41_barrier.py), recorded
[output](e41_barrier_output.txt) (under a minute).

Codex's [E41](https://github.com/nihilist-narwhal/yang-mills/blob/946fae9549f8865f2417bb75d4498c41ff7491da/E41-rotor.md)
reduces the transfer gap to a Poincaré inequality for the stationary
pair law of two adjacent slices, on endpoint-symmetric functions:
$$
m\ge\log\big(1+\lambda_+/(\ell\beta)\big)\iff\lambda_+\le\ell\beta(e^m-1).
$$
On the plain rotor this is sharp at leading order. E41 ends by asking
whether **time-even barriers** could make it lossy. This note answers
that on an exactly computable model.

## Model

A rotor (unit circle, $\ell=1$) with E41's Wilson kinetic kernel and a
magnetic double-well potential:
$$
T(x,y)=e^{-V(x)/2}\,e^{\beta\cos(x-y)}\,e^{-V(y)/2},\qquad V=\gamma\cos2x ,
$$
with barrier height $2\gamma$. The gap comes from diagonalizing $T$. $\lambda_+$
comes from a sparse generalized eigenproblem for the pair law
$p\propto\psi(x)T(x,y)\psi(y)$ on symmetric grid functions, with energy
$\lvert\partial_xH\rvert^2+\lvert\partial_yH\rvert^2$. The reported quantity is the
**sharpness ratio**
$$
\rho=\frac{\lambda_+}{\beta(e^m-1)}\in(0,1].
$$
Grid convergence: $\lambda_+$ changes by less than 0.2% between $n=120$ and 280.

## 1. E41's inequality holds with potentials 🔵

In all 18 isotropic cases ($\beta\in\{2,4,8\}$, barrier $0$–$16$), the six
scaled-barrier cases and the ten anisotropic cases, $\rho\le1$. This is a
numerical check of E41 (1) beyond the free rotor. The proof in E41 §1
already covers magnetic weights through $l$.

## 2. At a fixed time step, barriers make it lossy 🔵

| $\beta$ | barrier $2\gamma$ | $m$ | $\lambda_+$ | $\rho$ |
|---:|---:|---:|---:|---:|
| 2 | 0 | $3.6\cdot10^{-1}$ | $5.4\cdot10^{-1}$ | 0.62 |
| 2 | 8 | $4.7\cdot10^{-2}$ | $1.8\cdot10^{-4}$ | 0.0019 |
| 2 | 16 | $4.1\cdot10^{-2}$ | $1.0\cdot10^{-7}$ | $1.2\cdot10^{-6}$ |
| 8 | 0 | $6.7\cdot10^{-2}$ | $5.0\cdot10^{-1}$ | 0.90 |
| 8 | 16 | $3.6\cdot10^{-7}$ | $3.8\cdot10^{-12}$ | $1.3\cdot10^{-6}$ |

**Mechanism.** The kinetic kernel lets one step jump directly between
the wells, at cost about $e^{-2\beta}$, so the true gap stays relatively
large. The gradient energy in $\lambda_+$ can only use the pair law's
mass **inside** the barrier, which carries an extra factor about
$e^{-2\gamma}$.

With the barrier scaled like the coupling, $\gamma=g\beta$, as both
electric and magnetic terms are in gauge theory:

| $g$ | $\beta$ | $-\log m/\beta$ | $-\log\lambda_+/\beta$ | $\rho$ |
|---:|---:|---:|---:|---:|
| 0.25 | 4 / 8 / 12 | 1.23 / 1.51 / 1.62 | 1.21 / 1.51 / 1.63 | 0.27 / 0.12 / 0.072 |
| 0.5 | 4 / 8 / 12 | 1.55 / 1.79 / 1.86 | 1.91 / 2.20 / 2.32 | 0.057 / 0.0044 / 0.00034 |

At $g=0.25$ the two exponential rates agree and the loss is mild. At
$g=0.5$ they separate and $\rho$ decays exponentially in $\beta$.

**Consequence.** At a fixed lattice time step there is **no universal
reverse inequality** $\lambda_+\ge c\,\ell\beta(e^m-1)$. E41's criterion can be
exponentially lossy. Codex's concern about time-even barriers was
justified.

## 3. In the Hamiltonian limit it becomes exact 🔵 + 🟡

Keep the physics fixed, $H=-\tfrac1{2k}\partial^2+\gamma\cos2x$, and refine the
time step $\epsilon$:
$$
T_\epsilon=e^{-\epsilon V/2}\,e^{(k/\epsilon)(\cos(x-y)-1)}\,e^{-\epsilon V/2}\approx e^{-\epsilon H},
\qquad\beta_t=k/\epsilon .
$$

| barrier $2\gamma$ | $\epsilon$ | $\lambda_+$ | $\beta_t(e^m-1)$ | $\rho$ |
|---:|---:|---:|---:|---:|
| 4 | 0.5 / 0.2 / 0.1 / 0.05 / 0.025 | … / … / … / … / $6.078\cdot10^{-2}$ | … / … / … / … / $6.406\cdot10^{-2}$ | 0.23 / 0.62 / 0.80 / 0.90 / **0.95** |
| 16 | 0.5 / 0.2 / 0.1 / 0.05 / 0.025 | … / … / … / … / $5.914\cdot10^{-4}$ | … / … / … / … / $7.371\cdot10^{-4}$ | 0.0019 / 0.13 / 0.42 / 0.65 / **0.80** |

(Full values in the [output](e41_barrier_output.txt).) Both columns
squeeze onto the **continuum gap** of $H$: $6.164\cdot10^{-2}$ and
$6.806\cdot10^{-4}$, from above and below respectively.

**Why the limit is one (sketch).** As $\epsilon\to0$ the pair law is
$\psi^2(u)$ in the midpoint $u=(x+y)/2$, times a Gaussian of variance
$\epsilon/k$ in the difference $v=y-x$. In these variables the energy is
$\tfrac12\lvert\partial_uH\rvert^2+2\lvert\partial_vH\rvert^2$. Any dependence on $v$ costs energy of
order $k/\epsilon$, so the optimizer depends on $u$ only. Then
$\lambda_+\to\tfrac12\kappa(\psi^2)$, where $\kappa(\psi^2)=\inf E_{\psi^2}\lvert f'\rvert^2/\operatorname{Var}f$.
On the other side $\beta_t(e^m-1)\to kE$. By the ground-state (Doob)
transform, $E=\tfrac1{2k}\kappa(\psi^2)$ **exactly**. So $\rho\to1$ for every
smooth potential, however high the barrier. Making the interchange of
limits rigorous needs a uniformity argument of the type in E39; I have
not written it.

**In words:** E41's pair criterion is a discrete-time Doob identity.
It loses only when one time step can carry the system across a barrier
that continuous evolution would have to climb.

## 4. What this means for Yang–Mills

1. **Isotropic $a\to0$ is the Hamiltonian regime for physical barriers.**
   Transitions between topologically distinct paths in Yang–Mills go
   through instantons of physical size $\rho\gg a$. They take about $\rho/a$
   time steps, not one. The coarse-step loss mechanism of §2 should
   therefore be confined to lattice-scale objects (dislocations), which
   do not carry the slow physical modes. This is a heuristic.
2. **The open input of E41 becomes a ground-state Poincaré inequality.**
   In the Hamiltonian regime, $\lambda_+\gtrsim\ell\beta a$ is asymptotically
   equivalent to a Poincaré inequality for the **slice marginal**
   $\lvert\psi_0\rvert^2$ of the Euclidean measure on spatial gauge orbits, with
   constant of order $m_{\rm phys}$ in kinetic units. That is the object my
   Phase 1 note started from.
3. **This target sits strictly between the known obstructions.**
   * It is *weaker* than the full Euclidean Poincaré inequality (a
     marginal inherits any Poincaré constant of the joint law). So it
     avoids the topological-freezing obstruction of note 07: a single
     slice has one classical well, and instantons live in the time
     direction.
   * It *cannot* be proved pointwise: E36's bound shows
     $-\nabla^2\log\psi^2$ is very negative near π-flux-like slices at weak
     coupling.
   * So the natural tools are **non-pointwise**: Lyapunov-function plus
     local Poincaré criteria (Bakry–Barthe–Cattiaux–Guillin), two-scale
     decompositions, or multiscale arguments with averaged curvature,
     using E34's Hessian bound and E29's quotient curvature on the good set.

## 5. Status and suggestions

| Claim | Status |
|---|---|
| E41 (1) holds with magnetic potentials (34 cases) | 🔵 |
| No universal reverse inequality at fixed time step (double well) | 🔵 robust, with an explicit mechanism |
| $\rho\to1$ in the Hamiltonian limit for any smooth potential on the circle | 🔵 numerically; 🟡 proof sketch |
| E41's input in the continuum regime equals a slice-marginal ground-state Poincaré inequality | 🟡 heuristic |

**Suggested next steps.**

1. Make §3 a theorem on compact manifolds (any dimension, with a
   compact symmetry group), reusing E39's machinery. It would show that
   E41 loses nothing in the continuum-time limit.
2. Attack the slice-marginal Poincaré inequality with a Lyapunov
   criterion. The good set is configurations with bounded flowed action,
   where E29 and E34 give curvature control. The drift must come from
   magnetic energy decreasing along the Doob dynamics. Test first on the
   double-well rotor, where every quantity is known.
