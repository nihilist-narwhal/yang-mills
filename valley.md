# How a commutator shortens the memory of a magnitude

[Proof map](proof-map.md) · [The scalar obstruction](surface.md) · [Numerical check](check_valley.py)

**Scope.** This is a one-spatial-site SU(2) Wilson calculation
with an infinite time axis. The mechanism is transverse confinement
in a narrowing potential valley, familiar from bosonic matrix
quantum mechanics (compare B. Simon, *Some quantum operators with
discrete spectrum but classically continuous spectrum*, Ann. Phys.
146, 1983). We give the argument directly for the discrete Wilson
transfer and its scaling limit. No novelty claim is intended.

Two large color vectors can be exactly parallel at zero magnetic
cost. To stay parallel as the vectors grow, their transverse
fluctuations must become smaller. Restricting those fluctuations
costs kinetic energy. This confines even the length variables.
There is a different, very slow signal in the signs of the loops.

## 1. Which predictions lose memory?

Use $d$ spatial loops $q_i=(s_i,v_i)\in SU(2)=S^3$ at the same
vertex. Take a fixed graph of interacting pairs with fixed positive
edge weights $a_{ij}$. The actual one-site spatial Wilson torus
in three directions has the complete graph with weights one.
Temporal gauge on an open time interval gives
$$
 V(q)=\sum_{ij}a_{ij}(1-\operatorname{Re}[q_i,q_j])
       =2\sum_{ij}a_{ij}|v_i\times v_j|^2,\qquad
 T=P K P,\quad P=e^{-\beta V/2}.
$$
The bracket denotes the group commutator and each pair occurs
once. $K$ is the product of independent convolutions by normalized
$e^{\beta\operatorname{Re}q}$ relative to probability Haar.
Each temporal square compares the same loop on adjacent slices.
The positive scalar normalization of $T$ cancels in all ratios.
Integrating temporal gauge links projects onto simultaneous
conjugation invariants, since the kinetic and multiplication
operators commute with this projection.

First consider readings invariant under simultaneous conjugation
and under **each** $q_i\mapsto-q_i$ separately. Call this the
even sector. The scalar $A=|v_1|^2=1-s_1^2$ qualifies. The
half trace $s_1$ does not. The latter distinguishes center signs
of a winding loop. Gauge invariance alone does not remove it.

Let $\lambda_0>\lambda_1\ge\cdots$ be the transfer eigenvalues
in the even sector and $u_0$ the positive normalized ground state.
The strictly positive continuous kernel gives a simple top
eigenvalue on the full space and $u_0$ has all the symmetries.
The spectrum is nonnegative: the expansion of
$e^{\beta q\cdot q'}$ in tensor powers is positive definite.
Define the stationary Markov chain with transition
$T(q,dq')u_0(q')/(\lambda_0 u_0(q))$ and marginal $u_0^2dq$.
By unitary conjugacy its **optimal** centered correlation between
even readings separated by $m$ steps is
$$
                e^{-m g_\beta},\qquad
       g_\beta=-\log(\lambda_1/\lambda_0).
$$
This statement uses the equilibrium transfer chain. The ends
of an arbitrary frozen Wilson box have a different law.

**Result.** For fixed $d$ and graph with no isolated vertices,
write $h=\beta^{-1/3}$. Then
$$
 \frac{1-\lambda_j}{h}\longrightarrow E_j,\qquad
 \frac{g_\beta}{h}\longrightarrow E_1-E_0>0,                 \tag{1}
$$
for every fixed index, where the $E_j$ are eigenvalues on
simultaneous rotation invariants of
$$
 H=-\tfrac12\sum_i\Delta_{x_i}+
          2\sum_{ij}a_{ij}|x_i\times x_j|^2,\qquad x_i\in\mathbb R^3.
$$
The normalized correlation of $A$ at $m=\lfloor t/h\rfloor$
converges for $t>0$ to a strictly positive number bounded by
$e^{-t(E_1-E_0)}$. Thus even this fixed size reading has a memory
time of order $\beta^{1/3}$.

With the commutators switched off, the centered $A$ is a degree-two
spherical harmonic. Its exact correlation is
$(I_3(\beta)/I_1(\beta))^m$ by the zonal convolution formula on
$S^3$ (integrate against $\sin(3\theta)/\sin\theta$).
The rate is $4/\beta+O(\beta^{-2})$ by the fixed-order Bessel
expansion. The same long memory remains on any isolated loop.
With the interactions on, allowing center-odd signals instead
gives a rate smaller than any power of $h$ for the slowest
nonconstant channel, as proved below.

## 2. An uncertainty estimate on the original compact group

Write $D(f)=\langle f,(1-T)f\rangle$. Exactly,
$$
 D(f)=\int(1-P^2)|f|^2+\langle Pf,(1-K)Pf\rangle .
$$
For $b=K Pf$ this implies
$$
 \|b-f\|_2\le 2\sqrt{D(f)},\qquad
 \|\nabla b\|_2^2\le C\beta D(f),\qquad
 \int\min(\beta V,1)|b|^2\le C D(f).                         \tag{2}
$$
For the first inequality use $(1-P)^2\le1-P^2$ and
$(1-K)^2\le1-K$. For the second, differentiate the normalized
kernel in a unit tangent direction at $q_i$. The score is
$\beta e\cdot q'_i$, of conditional mean zero and second moment
at most $\beta$. Indeed integration by parts under rotation
in the $q_i,e$ plane gives
$\beta E(e\cdot q'_i)^2=E(q_i\cdot q'_i)$. Subtract $Pf(q)$
under the derivative, use Cauchy–Schwarz, and integrate the
squared differences against $K$. The third inequality follows
from the first and $1-e^{-x}\ge(1-e^{-1})\min(x,1)$.

Put $r=\max_i|v_i|$. There exist $c>0,h_0>0$ such that for
$h<h_0$, $1\le R\le 1/h$ and $f$ supported on $r\ge Rh$,
$$
                     D(f)\ge c h R\|f\|^2.                   \tag{3}
$$
Normalize $f$. For each $i$ choose a neighbor $j$. At fixed
$q_i$ choose a measurable unit normal to $v_i$ in three-space.
In the strip $|v_j\cdot n|\le\delta=h/\sqrt R$,
$$
 \int_{\rm strip}|b|^2
 \le C\delta(\|b\|^2+\|b\|\,\|\nabla_j b\|).
$$
This is the one-dimensional supremum estimate applied along
the $S^3$ coordinate $v_j\cdot n$ on $[-1/2,1/2]$, whose metric
and density are bounded there. No derivative of the normal is
taken. Off that strip when $|v_i|\ge Rh$,
$\beta V\ge c\beta R^2h^2\delta^2=c h R$. By (2), summing over
$i$ gives
$$
 \int_{r\ge Rh}|b|^2\le C\left(h+\sqrt{D(f)/(hR)}+D(f)/(hR)\right).
$$
If $D(f)<c' hR$, the left side is at least
$(1-2\sqrt{c'})^2$ for small $c'$, a contradiction. This proves
(3). All constants here may depend on the finite graph.

### Tails and the sign obstruction

For a normalized real eigenfunction $u$ with $1-\lambda\le C_0 h$
let $F(R)=\int_{r\ge Rh}u^2$. Take a cutoff $\chi$ zero up to
$Rh$ and one from $2Rh$, linear between. The exact identity
$$
 D(\chi u)=(1-\lambda)\|\chi u\|^2+
 \tfrac12\iint T(q,q')(\chi(q)-\chi(q'))^2u(q)u(q')\,dq\,dq'
$$
allows a direct bound on the last term in absolute value.
An endpoint may lie just inside the cutoff radius, so we use
the larger tail at half that radius:
$$
        C h R^{-2} F(R/2)+C e^{-cR^2/h}.                       \tag{4}
$$
For (4), symmetrize using $2|uu'|\le u^2+u'^2$ and $T\le K$
pointwise. When $r(q)\ge Rh/2$ use the Lipschitz constant
$1/(Rh)$ and the mean squared jump $O(\beta^{-1})$.
Otherwise a nonzero difference requires a jump at least $Rh/2$.
The Gaussian tail follows by integrating the kernel
$\exp(-\beta |q_i-q'_i|^2/2)$ in polar coordinates.

Combining (3) and (4), for $R$ above a fixed constant and
$2R\le1/h$,
$$
 F(2R)\le C R^{-3}F(R/2)+C(hR)^{-1} e^{-cR^2/h}.
$$
Induction in powers of three, starting at $F\le1$, gives
$F(R)\le C_p(1+R)^{-p}$ for every fixed $p$, uniformly for
small $h$. This gives tightness and convergence of polynomial
moments once local convergence is known.

For the ground state choose instead a smooth odd cutoff of
$s_1$ equal to $\pm1$ for $\pm s_1\ge1/2$. It gives a
conjugation-invariant trial vector $\chi u_0$ orthogonal to
$u_0$ with norm tending to one. A change of cutoff value
requires either an endpoint with $r\ge1/2$ or a jump of fixed
positive size. By the same identity, splitting off large jumps
as in (4), its Rayleigh loss relative to the top is $O_p(h^p)$
for every $p$. Here $1-\lambda_0=O(h)$ follows already from
a compact trial in §3. This explains the sector restriction.

## 3. Passing from the transfer to the matrix oscillator

The operator $H$ is defined by the closed nonnegative Schrödinger
form. It has compact resolvent. Indeed for each $i$, at fixed
$x_i$ use one neighbor $j$. In the direction $y$ of $x_j$
normal to $x_i$, the kinetic energy in $y$ plus
$2a_{ij}|x_i|^2 y^2$ dominates $c|x_i|$ by completing the
oscillator square. Sum these inequalities with a sufficiently
small common factor to allow bounded reuse of terms and retain
half the kinetic energy. This controls tails in all variables
and gives local compactness by Rellich. Positivity improvement
of the heat kernel by Feynman–Kac gives a simple positive ground
state, necessarily invariant. The invariant subspace therefore
has $E_1>E_0$. Smooth compact invariant functions are a form
core by cutoff, convolution and rotation averaging.

On even functions fold each hemisphere to $s_i>0$ using its
center sign and put $v_i=h x_i$ there. The folded Haar density
in $x$ is
$$
 J_h(x)=\prod_i\frac{h^3}{\pi^2\sqrt{1-h^2|x_i|^2}},
                \qquad |x_i|<1/h.
$$
Multiplication by $J_h^{1/2}$ maps the folded functions
isometrically to ordinary $L^2$ on these balls. Extend by
zero outside. For a smooth compact invariant test $f$, write
$f_h$ for its inverse image for small $h$. In these coordinates
$$
                h^{-1}(1-T)f_h\longrightarrow H f
                         \quad\text{strongly in }L^2.           \tag{5}
$$
Here $P=\exp(-h V_{\rm quartic}(x)/2)$ exactly. To see the
kinetic term, in an orthonormal tangent frame at each input
write the output as $q\cos\theta+\omega\sin\theta$.
The direction is uniform and the angle density is proportional
to $\sin^2\theta\exp(\beta\cos\theta)$. Rescaling the angle by
$\sqrt\beta$ gives $E\sin^2\theta=(3+o(1))/\beta$ and absolute
moments of order $k$ bounded by $C_k\beta^{-k/2}$ for the
chord. Thus on compact $x$ the rescaled jump has mean $O(h^3)$,
second moment $h(I+o(1))$ (the tangent projection in the vector
coordinates is $I-h^2x_ix_i^T$), and third absolute moment
$O(h^{3/2})$. Folding across the equator has exponentially
small probability there. Taylor expansion gives $\Delta/2$
for $(K-I)/h$. On compact sets the nonconstant part of the
Jacobian factor differs from one in $C^3$ by $O(h^2)$.
Outside a fixed larger compact set, Jensen and symmetry of
$K$ bound the squared norm of the leaked test by
$C\exp(-c/h)$ since a jump of order $h$ is needed. These
estimates prove (5), also for the inner factor $P f_h$.

By min–max on compact tests, $\limsup(1-\lambda_j)/h\le E_j$.
For the reverse direction take the first $j+1$ normalized
eigenfunctions along any subsequence with converging rescaled
eigenvalues. For each one, (2) gives an approximation $b$ with
norm error $O(\sqrt h)$ and $\|\nabla b\|_2\le C/h$. After
rescaling this bounds the local $H^1$ norm, including the smooth
Jacobian factor. Local Rellich and the tails from §2 give a
further subsequence with strong global convergence of the
eigenfunctions. Their limits remain orthonormal. Testing against
(5) identifies the limiting eigenvalue equations in distributions
(average an arbitrary test over rotations). The solutions lie in
the form domain by the gradient estimate on each fixed ball
with limiting bound independent of its radius and the polynomial
tail bounds. The min–max principle for $H$ gives the reverse
inequality. This proves (1), with no requirement of simple
excited eigenvalues.

Let $U_0$ be the limiting normalized positive ground state,
$B=|x_1|^2-\int |x_1|^2 U_0^2$ and $w=B U_0$. The moment
bounds give strong convergence to $w$ of the
equilibrium-centered $h^{-2} A u_0$ in the even
sector. More explicitly one subtracts $E_{u_0^2}A$ from $A$
before multiplying. For $m=\lfloor t/h\rfloor$, the transfer
correlation tends to
$$
      \frac{\langle w,e^{-t(H-E_0)}w\rangle}{\|w\|^2}.
$$
Indeed use spectral convergence first on finitely many full
eigenspaces. The remaining operator norm is at most
$(\lambda_{j+1}/\lambda_0)^m$, whose limiting bound tends to
zero as $j\to\infty$. The vector $w$ is nonzero and orthogonal
to $U_0$. This proves the stated strict positivity and upper
bound for the size correlation.

## 4. Numerical test with two loops

[check_valley.py](check_valley.py) uses angular harmonics rather
than a small-field expansion. For two loops let $z$ be the dot
product of their axes and put $s_i=\cos\theta_i$. At fixed
angular momentum $\ell$ the basis has factor $P_\ell(z)$ and
radial factors
$\sin^\ell\theta_i\, C_{p_i-\ell}^{\ell+1}(\cos\theta_i)$
with $p_i$ even and $p_i\ge\ell$. These are simultaneous
conjugation singlets. $K$ is diagonal with factors
$I_{p_i+1}(\beta)/I_1(\beta)$. The script applies
$S=\sqrt K P^2\sqrt K$ on this basis by product quadrature.
It shares the nonzero eigenvalues of $T$. For normalized top
vector $u$ of $S$, the corresponding vector for $T$ is
$P\sqrt K u/\sqrt{\lambda_0}$. Thus for centered size $A_c$,
put $v=\sqrt K P^2 A_c\sqrt K u/\lambda_0$.
The covariance at lag $m\ge1$ is
$\langle v,(S/\lambda_0)^{m-1}v\rangle$.

| $\beta$ | Lag | Free size correlation | Coupled size correlation | Coupled $\beta^{1/3}g_\beta$ |
|---:|---:|---:|---:|---:|
| 4 | 2 | 0.116932 | 0.182075 | 1.21150 |
| 16 | 3 | 0.461973 | 0.153985 | 1.36429 |
| 64 | 4 | 0.777296 | 0.146757 | 1.75977 |
| 256 | 6 | 0.910344 | 0.143441 | 1.88662 |
| 1024 | 10 | 0.961672 | 0.123162 | 1.93910 |

These are truncated numerical values at rounded lags, with
two resolutions per row and exact free checks. Agreement of
resolutions is a diagnostic only. In particular at $\beta=4$
the interaction increases this correlation. The argument is
asymptotic. These numbers cannot be substituted for the
conditional end correlation in [the replica criterion](replica.md).

## 5. The volume test

There is an immediate stress test in three spatial dimensions.
Define a separate ansatz with all spatial links of direction $i$
equal to $q_i(t)$ on each slice, all temporal links one and one
Haar measure per collective loop. On a periodic side-$L$ lattice,
each action term simply repeats $L^3$ times. Thus this ansatz
has $\beta_{\rm eff}=\beta L^3$ and the even-sector decay rate
in lattice time steps is asymptotic to
$$
                 (E_1-E_0)\,\beta^{-1/3}/L.
$$
It vanishes as $L$ grows. This ansatz is neither the marginal
law of the Wilson zero mode nor a variational spectral bound.
It discards all internal fluctuations. It shows exactly why
putting the same commutator on more identical cells cannot
explain a volume-independent rate.

**Follow-up.** [The static determinant](holonomy.md) allows spatially varying fields and integrates
out the transverse Gaussian modes while holding the collective
loop fixed. The nonconstant modes lower the half-turn cost and
the total still scales as inverse side. A useful calculation must distinguish
a change of kinetic normalization from an actual change in the
normalized transfer ratio. It must also keep track of spatial
volume. An extensive unnormalized energy by itself already
occurs in the ansatz above.
