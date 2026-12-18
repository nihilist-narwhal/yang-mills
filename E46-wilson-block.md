# E46. A high-action bound on the entire low band of Wilson transfer

[Flux obstruction](E44-flux.md) · [Hamiltonian estimate](E45-block.md) · [Transfer normalization](E26-barrier.md) · [Checks](check_block_drift.py)

**Result.** The spatial block estimate can be proved directly for
isotropic four-dimensional SU(2) Wilson theory. It holds at every
coupling and finite volume. The useful regime is large $\beta$.
It controls events on one spatial slice. No Hamiltonian limit,
vacuum score bound, or assumption of a mass gap enters.

Use the spatial Wilson action $S=\sum_p(1-\operatorname{tr}(U_p)/2)$.
Split the links into a set $B$ and its complement. Let $S_B$ count
plaquettes entirely in $B$, $n_\partial$ count mixed plaquettes,
and $d_e$ count internal plaquettes incident to $e\in B$. Require
ordinary squares with four distinct vertices. Define
$$
             K_B=\frac32\sum_{e\in B}\log(2+d_e).
$$
Let $\tau$ be the vacuum eigenvalue and $P_R$ project onto physical
transfer eigenvectors with ratios at least $e^{-R}$, $R\ge0$.
Then for the multiplication projection $A_t=\mathbf1_{\{S_B\ge t\}}$,
$$
 \boxed{\quad\|P_R A_t P_R\|
     \le \min\{1,\exp[R+K_B-\beta(t-n_\partial)]\}.\quad}       \tag{1}
$$
This norm is the largest probability of the event over **all**
normalized superpositions in the band. The estimate is independent
of the number of states there. The boundary cost limits the
resolution of the estimate.

## 1. Remove the exterior before bounding the vacuum

Use normalized Haar, $z(U)=\operatorname{tr}U/2$ and
$q_s(U)=e^{-s(1-z(U))}/Z_s$. Work before gauge projection with
$T=e^{-\beta S/2}Q_\beta e^{-\beta S/2}$, where $Q_\beta$ is
the product convolution by $q_\beta$. This is positive semidefinite
by the exponential inner-product expansion, and its simple positive
top vector is invariant. The physical restriction agrees with the
transfer including the temporal gauge average up to an overall
scalar fixed here. In particular $T\ge\tau e^{-R}P_R$ even on
the full link space.

Let $T_{\rm out}$ keep only exterior links and entirely exterior
plaquettes, with top $\tau_{\rm out}$. Define $T_B,\tau_B$
analogously. If $W$ counts mixed plaquette action, then
$$
 T=e^{-\beta W/2}(T_B\otimes T_{\rm out})e^{-\beta W/2},
 \qquad
 \tau\ge e^{-\beta n_\partial}\tau_B\tau_{\rm out}.             \tag{2}
$$
For the lower bound use the product of the two normalized positive
ground vectors. Divide its Rayleigh integral by $\tau_B\tau_{\rm out}$.
This leaves the mean of $e^{-\beta(W(X)+W(Y))/2}$ under independent
stationary pairs of the two subsystems. Each mixed square has mean
action one at either endpoint. At a vertex where the square changes
subsystem, the vertex center flip in just one subsystem negates
the square trace and preserves that subsystem's vacuum law. Jensen
proves (2). This also covers mixed squares with two edges on each
side of the split.

On the other hand $A_t$ commutes with the magnetic weights and
$\|Q_{\beta,B}\|=1$. Dropping the nonnegative mixed action in the
two outer multiplication norms gives
$$
 \tau e^{-R}\|P_R A_t P_R\|
   =\tau e^{-R}\|A_t P_R A_t\|
   \le \|A_t T A_t\|\le e^{-\beta t}\tau_{\rm out}.             \tag{3}
$$
The equality is the equality of the squared norms of $A_tP_R$
and its adjoint. The entire exterior eigenvalue cancels.

## 2. The internal cost is bounded uniformly in coupling

We claim $\tau_B\ge e^{-K_B}$. Use the normalized trial amplitude
$\prod_e\sqrt{q_{s_e}}$ with $s_e=(2+d_e)\beta$ and
$a_e=E_{q_{s_e}}z\in[0,1]$. This trial need not be invariant.
Write its Rayleigh integral as an expectation with independent
links at **both** endpoints drawn with densities $q_{s_e}$.
Taking the logarithm and applying Jensen yields
$$
 \log\tau_B\ge
 \sum_e \left[\log(Z_{s_e}/Z_\beta)
      +s_e(1-a_e)-\beta(1-a_e^2)\right]
    -\beta\sum_{p\subset B}\left(1-\prod_{e\in p}a_e\right).
$$
Indeed the mean link and inverse link are both $a_e I$.
The kinetic term uses independent endpoint links. Since
$1-a_e^2\le2(1-a_e)$ and $1-\prod a_e\le\sum(1-a_e)$,
the entire nonlogarithmic part is nonnegative by the choice of
$s_e$. Finally $s^{3/2} Z_s$ is nondecreasing. The change of
variable $v=s(1-z)$ writes it as
$$
          \frac{2}{\pi}\int_0^\infty e^{-v}
                 \sqrt v\,\sqrt{(2-v/s)_+}\,dv .
$$
This gives the claim and proves (1) by (2)–(3).

## 3. Specified sets and connected clusters

For an induced $b$-cell cube in a sufficiently large spatial
torus, $n_p=3b^2(b+1)$, $n_e=3b(b+1)^2$ and $n_\partial/n_p=4/b$
by E45. For any $j$ cubes separated so no square meets links of
two selected cubes, apply (1) to the union. Writing
$$
     D=\beta n_p(\rho-4/b)-\tfrac32 n_e\log6 ,
$$
we get probability at most $\exp(R-jD)$ that all $j$ have
$S_B/n_p\ge\rho$. Only one copy of $R$ is needed. When tiling
by $b\ge2$ cubes with an even number per direction, at least four,
use the parity coloring and spanning walk of E45 §5. The
probability that a fixed root lies in a face-connected cluster
of at least $j$ such cubes is bounded for $D>0$ by
$$
        \min\{1,36^{j-1}\exp(R-D\lceil j/8\rceil)\}.
$$
This gives volume-independent exponential decay in $j$ once
$D>8\log36$. For example set $b=\lceil4\beta\rceil$ and
$\rho=4/\beta$. As $\beta$ grows, $D/n_p$ has lower limit at
least $3-\tfrac32\log6>0$. These blocks have action threshold
of order $1/\beta$ in plaquette units. At $\beta=16$ and
$b=64$, $D/n_p>0.27$. These are analytic sufficient values,
not measurements of the typical action.

## 4. Check and limitation

The script also checks (1) on a single isolated spatial square.
The physical states are class functions of the holonomy. The
four-link kinetic operator on character $j$ (dimension $j$)
has eigenvalue $(I_j(\beta)/I_1(\beta))^4$ by character
orthogonality, or integration of $\sin(jx)\sin x$ against
$e^{\beta\cos x}$. With that kinetic operator the script forms
the symmetric magnetic sandwich on a sine grid and computes the
largest probability of $S_B\ge1$ on the full numerical band
$R=5$. This finite truncation tests the normalization and the
operator norm calculation only.

The low band can still contain many nearly degenerate states
on the low-action region, as [E26](E26-barrier.md) and
[E27](E27-count.md) illustrate. The estimate permits isolated large
plaquettes, thin flux structures and slowly varying fields within
good cubes. It gives no mixing theorem there. A lower spectral
gap and a continuum construction both remain open.
