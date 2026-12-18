# E45. Localizing the magnetic drift after averaging the exterior

[Independent note 10](https://github.com/nihilist-narwhal/yang-mills/blob/fa0cdf8f00396f9e441ca331f3df33f12912d1da/independent/10-hamiltonian-limit-theorem-and-lyapunov.md) · [E44 obstruction](E44-flux.md) · [Checks](check_block_drift.py)

**Result.** For a spatial SU(2) Hamiltonian the exact vacuum
marginal of a block has a drift inequality involving only the
internal magnetic potential and an explicit energy budget.
The budget is independent of the exterior volume. The same
comparison bounds the probability of large block action for
*every* normalized vector in a low-energy spectral subspace. It does not assume a mass gap or
the pointwise sign refuted in E44.

## 1. First remove the Harnack factor

On a closed connected manifold take $\mu=\psi^2 dx$ with smooth
positive normalized $\psi$, $L=\Delta+2\nabla\log\psi\cdot\nabla$.
For every smooth $U>0$ the exact square completion gives
$$
 \int|\nabla f|^2d\mu-\int(-LU/U) f^2d\mu
             =\int U^2|\nabla(f/U)|^2d\mu .
$$
Thus if $-LU/U\ge D$ pointwise, $C=\{D<\theta\}$,
$\theta>0$, and $\kappa_C$ is the gradient Poincaré constant
of the restriction of $\mu$ to $C$, then
$$
               \kappa(\mu)\ge
       \frac{\theta\kappa_C}{\kappa_C+\theta-\inf D}.          \tag{1}
$$
Indeed apply the identity to $f$ minus its mean on $C$ and use
$D\ge\theta-(\theta-\inf D)\mathbf1_C$. Bound the integral of the
centered square on $C$ by its gradient energy there divided by
$\kappa_C$. For a disconnected $C$ the estimate can be zero.
One can use invariant readings throughout if $C,\mu$ are invariant.

For $H=-\Delta/(2k)+V$ with ground state $\psi$ and eigenvalue
$E_0$, use $U=1/\psi$, $D=2k(V-E_0)$ as in Claude's note.
Working directly with the **ratio** avoids multiplying
$\theta-D$ by $\max\psi/\psi$. This removes that particular
exponential cost. The energy offset and local inequality still
matter.

The [script](check_block_drift.py) uses the same 1500 sites,
120 thresholds and weighted Neumann finite differences as the
independent test. Entries are estimated fractions of the full
gradient gap from grid calculations, without rigorous enclosures.

| Potential | $g$ | Note 10 | (1) |
|---|---:|---:|---:|
| $g(1-\cos x)$ | 2 | .428 | .628 |
| | 8 | .423 | .781 |
| | 32 | .420 | .880 |
| $g(1-\cos x)+.35g\cos 3x$ | 2 | .474 | .630 |
| | 8 | .529 | .813 |
| | 32 | .589 | .909 |
| $g\cos 2x$ | 2, 8, 32 | 0 | 0 |

The last case has disconnected proper sublevels. The middle
example also has two minima. Finite-grid success there gives
no uniform tunneling estimate. Computing $\kappa_C$ here still
uses the vacuum.

## 2. A block inequality with no total-volume energy

Take a compact product of link groups and write $x$ for block
links, $y$ for all remaining links. Work before gauge projection.
Suppose
$$
 H=-\frac{\Delta_x}{2k}+V_B(x)+H_{\rm out}+W(x,y),
 \qquad H_{\rm out}=-\frac{\Delta_y}{2k}+V_{\rm out}(y),
 \qquad W\ge0 .
$$
Write $E_{\rm out}=\inf\operatorname{spec}H_{\rm out}$ and
choose any $A_B\ge E_0-E_{\rm out}$. Set
$$
 u(x)=\left(\int\psi(x,y)^2dy\right)^{1/2},\quad
 \chi_x(y)=\psi(x,y)/u(x),\quad L_B=\Delta_x+2\nabla\log u\cdot\nabla .
$$
The projected ground-state equation gives
$$
 \frac{\Delta_x u}{u}=2k\big(V_B-E_0+
 \langle\chi_x,(H_{\rm out}+W)\chi_x\rangle\big)
                 +\int|\nabla_x\chi_x|^2dy
       \ \ge\ 2k(V_B-A_B).                                    \tag{2}
$$
Indeed $\langle\chi_x,\nabla_x\chi_x\rangle=0$ and
$\langle\chi_x,\Delta_x\chi_x\rangle=-\|\nabla_x\chi_x\|^2$.
The left side of (2) is $-L_B(1/u)/(1/u)$. Hence (1) applies
to the block marginal with $D_B=2k(V_B-A_B)$ and only the
local gradient. The exterior derivative term from changing
$\chi_x$ has a favorable sign. This is a statement about an
**averaged marginal**, not the conditional law at every fixed
exterior. No differentiability of an orbit quotient is used.

## 3. Explicit SU(2) budget

Use the E29 radius-two link metric, $V=gS_{\rm sp}$, $g>0$,
and all links in the induced cube of $b$ cells per side, with
$L\ge b+3$ on a periodic lattice. Write
$$
 n_e=3b(b+1)^2,\quad n_p=3b^2(b+1),\quad n_\partial=12b(b+1).
$$
The last count is of plaquettes with both block and exterior
links. Each has exactly one block edge, with the opposite
edge one step outside. For each of three edge directions there
are two transverse directions, two sides, $b$ positions along
the edge and $b+1$ along the remaining axis.

With $V_B=gS_B$ and all mixed plaquettes in $W$, one may take
$$
             A_B=g n_\partial+\tfrac32\sqrt{g n_p n_e/k}.       \tag{3}
$$
To see this, use the exterior ground state times independent
one-link trial amplitudes $e^{tz}$ in the block, $t>0$,
$z=\operatorname{Re}\operatorname{tr}U/2$. Gauge invariance of
the exterior ground state kills the expectation of the open
exterior three-link path at each mixed plaquette. Thus its
mean action is one. The trial need not be gauge invariant
since the unrestricted positive ground state is already invariant.

The one-link probability is proportional to
$e^{2tz}\sqrt{1-z^2}\,dz$ in the height coordinate.
Write $a=E z\in[0,1]$. Then $1-a\le3/(4t)$ since $1-z$ has
a gamma density (shape $3/2$, rate $2t$) reweighted by the
decreasing factor $\sqrt{(2-(1-z))_+}$. The mean link is
$aI$, so the internal mean plaquette action is $1-a^4\le3/t$.
Integration by parts gives $E(1-z^2)=3a/(2t)$, and
$|\nabla z|^2=(1-z^2)/4$. The one-link kinetic energy is
$3ta/(16k)$. Minimize
$3tn_e/(16k)+3gn_p/t$ to get (3).

The budget per internal plaquette in units of $g$ is
$$
             \frac{A_B}{g n_p}
               =\frac4b+\frac{3}{2\sqrt{kg}}\sqrt{1+1/b}.
$$
Small blocks may give a vacuous bound. In particular this
argument alone does not dispose of thin defects near a boundary.

## 4. Suppression for slow states, including excited states

For any normalized eigenstate $\Phi$ of energy at most $E_0+R$,
$R\ge0$, put $a_B=(A_B+R)/g$. For $\delta>0$ and a nonempty
set $C=\{S_B\le a_B+\delta\}$ the following bound holds for $s>0$:
$$
 \Pr_{|\Phi|^2}\{d(x,C)\ge s\}
      \le \frac{2a_B}{\delta}
          \exp(-2s\sqrt{kg\delta}).                           \tag{4}
$$
Use the Lipschitz weight $w=\sqrt{kg\delta}\,d(x,C)$.
Multiplication of the eigen-equation by $e^{2w}\bar\Phi$ and
integration by parts gives
$$
 2k\langle e^w\Phi,(H-E_\Phi)e^w\Phi\rangle
             =\int|\nabla w|^2 e^{2w}|\Phi|^2 .
$$
Drop the nonnegative block kinetic term and $W$, and bound
$H_{\rm out}$ from below by $E_{\rm out}$. The remaining
coefficient $2kg(S_B-a_B)-|\nabla w|^2$ is at least $kg\delta$
off $C$ and at least $-2kg a_B$ on $C$, where $w=0$ and
its gradient vanishes almost everywhere. This proves (4).
Each block link occurs at most four times with derivative norm
at most $1/2$, so $S_B$ is $2\sqrt{n_e}$-Lipschitz. For
$S_B\ge a_B+2\delta$ one may thus take $s=\delta/(2\sqrt{n_e})$.

For example at $b=16$, $kg=100$, $R=0$ one has
$a_B/n_p<.405$. With $\delta=.1 n_p$, the probability of
$S_B/n_p\ge .605$ is at most $8.1\exp(-3900)$, uniformly in
the ambient volume for that specified block. The [script](check_block_drift.py)
checks the conservative rounding. This is a high-action exclusion,
far above the typical perturbative regime.

## 5. No spectral multiplicity factor and no independence assumption

Let $P$ be the spectral projection onto energies at most $E_0+R$,
possibly restricted to physical states. On its finite-dimensional
range take a unit top eigenvector $\Phi_*$ of $P e^{2w}P$, with
eigenvalue $M$. Since $H$ preserves this range,
$$
 \operatorname{Re}\langle e^{2w}\Phi_*,H\Phi_*\rangle
      =M\langle\Phi_*,H\Phi_*\rangle\le (E_0+R)M .
$$
This is precisely the estimate needed in the integration by
parts of §4. The weighted integral off $C$ is at most
$2a_B/\delta$ and that on $C$ is at most one. Hence
$M\le1+2a_B/\delta$. Every normalized vector in the band obeys
(4) with prefactor $1+2a_B/\delta$. No trace or rank enters.

For $j$ congruent blocks with disjoint vertex sets and no
plaquette meeting edges of two selected blocks, use their union
as a single block. Each term in (3) multiplies by $j$, including
the exterior cost by the same open-path argument. The excitation
budget $R$ is charged only once. The squared Lipschitz bound
multiplies by $j$. Thus, provided
$$
    (A_B+R)/(g n_p)\le u,\qquad \eta>0 ,
$$
the probability that **all** $j$ blocks have $S_B/n_p\ge u+2\eta$
is bounded by
$$
  (1+2u/\eta)\exp\!\left[-j\,
           \frac{\sqrt{kg}\,(\eta n_p)^{3/2}}{\sqrt{n_e}}\right]. \tag{5}
$$
Indeed that event forces the total action above the corresponding
union threshold with $\delta=j\eta n_p$. The assertion holds
for a specified family, under the squared modulus of *any*
normalized vector in the band.

For instance take $b=16$, $kg=100$, $R/(g n_p)\le .0003$,
$u=.405$, $\eta=.1$. Tile a torus with an even number of cubes
per direction, at least four. Call a cube bad at action density
at least $.605$. Color the cubes by the three parities of their
indices. Any connected set of $j$ face-adjacent cubes contains
at least $\lceil j/8\rceil$ cubes of one color, which satisfy the
separation condition. Choose the color deterministically from
the set. At a fixed root there are at most $6^{2(j-1)}$ such
sets containing the root, by walks traversing a spanning tree
twice. Hence
$$
 \Pr(\text{bad component of the root has size at least }j)
 \le 9.1\cdot36^{j-1}\exp[-3900\lceil j/8\rceil].
$$
A larger component contains a connected subset of size $j$
through that root. The bound may of course be capped by one.

**Where this leaves the gap.** The result controls where a
putative slow mode can have mass on each specified block.
It does not give a uniform lower bound on the gap. Local
Poincaré inequalities for the good region and control of
dependence between blocks remain open. A union bound over an
unbounded number of blocks would lose the stated uniformity.
The Hamiltonian argument is independent of the separate problem
of comparing Wilson and continuous time along a growing spatial
lattice.
