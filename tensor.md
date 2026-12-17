# What survives a shared boundary in four dimensions?

[Campaign](README.md) · [Previous tests](walls.md) · [Free-field check](check_tensor.py)

Huang's [Ising manuscript](references/huang-2612.02399v1.pdf#page=11)
lists seven uses of arithmetic tensor geometry in §1.4. We borrow
the shared label of §§16.1 and 19.1.3. A cut keeps one actual
boundary configuration in every factor. The extra ingredient here
is the color representation of the Gaussian curl field. The
calculation uses symmetric tensor powers. The alternating minor
in §16.1 alone would miss the leading transmitted signal.

* 🟢 In the free curl model the largest linear response through a
  buffer is at most $C(k/R)^2$. On centered color singlets the
  optimal operator norm is exactly the **square** of the linear
  norm. A pair of plaquette energies admits a sharper estimate.
* 🟢 The finite Wilson argument below transfers the powers to a
  small range of growing lattice distances, with an explicit
  additive error. It uses the elementary comparison in
  [patch.md](patch.md). No continuum construction input is used.
* 🟡 A power estimate over much larger distances would suffice
  for the degree-eight and degree-nine prediction test under the
  other source assumptions. We include the coefficient argument
  for **mixed** local and distant terms.
* 🔴 The extension in scale, unrestricted decoding and the
  physical mass gap remain open. The free model itself is massless.

## 1. The shared boundary calculation

In a free four-dimensional lattice box take the cochain curl $d$
from edges to faces, $P$ the orthogonal projection on its image,
and $F$ three independent real Gaussian fields of covariance $P$.
This is the tree-gauge quadratic model of patch.md. Use one
color first. A centered linear observable corresponds isometrically
to a vector in $\operatorname{im}d$. The subspace for a face set
$A$ is $V_A=\operatorname{im}(P R_A^*)$, with $R_A$ restriction.
Let $A$ consist of all plaquettes in a vertex cube of side $k$.
Let $S$ be a disjoint set of faces at least $R$ steps away,
and assume the inner cube has at least $R$ clearance to the
ambient boundary. Constants allow fixed changes of distance ratios.
Take $k\le R$ and $R\ge 8$. Put
$$
 \rho=\|\Pi_{V_S}|_{V_A}\| .
$$

**Linear estimate.** For $h=P R_S^*v$, the field $h$ is closed
and $d^*h=d^*R_S^*v$ vanishes near $A$. Thus its cochain
Laplacian vanishes there, which in the interior is the ordinary
lattice Laplacian component by component. The interior estimate
$|h(p)|\le C R^{-2}\|h\|_2$ follows from the lattice mean value
bound. One direct proof runs the simple random walk from $p$
to the boundary of a sup cube of radius $s$ between $R/4$ and
$R/2$. At any face site the exit mass is at most $Cs^{-3}$.
Indeed drop the other faces and use the half-space hitting
distribution for its face. Its tangential Fourier transform is
$e^{-s\theta(t)}$ with $\cosh\theta=1+\sum_{i=1}^3(1-\cos t_i)$
by the harmonic recurrence and boundedness. Its integral is
$O(s^{-3})$ since $\theta(t)\ge c|t|$ on the frequency cube.
Average over the disjoint radii and apply Cauchy–Schwarz.

The local whitening estimate [patch.md (5)](patch.md#4-spending-the-boundary-budget-only-once)
gives $\|\Pi_{V_A}h\|\le C\|R_Ah\|$. Indeed the inverse square
root of the restricted covariance on its range is bounded.
Summing the interior estimate over $A$ now gives
$$
                       \rho\le C(k/R)^2.                       \tag{1}
$$
There is no volume factor for the outer data. For two interior
plaquettes $p,q$ at distance $r-1$ with clearance comparable
to $r$, we also have $|P_{pq}|\le Cr^{-4}$. Apply the interior
bound at $p$ to $h=P v$ for arbitrary unit $v$ supported in a
small cube of side proportional to $r$ about $q$. By duality,
$P e_p$ has norm at most $Cr^{-2}$ there. Apply the interior
bound again at $q$ on that cube. Bounded distances cost a constant.

**Tensor estimate.** Restore the three colors. On the first
Gaussian chaos the conditional expectation from $A$ to $S$ is
$K\otimes I_3$, $K=\Pi_{V_S}|_{V_A}$. On chaos $j$ it is its
$j$-th symmetric tensor power. This follows by conditioning
$\exp(X(u)-\|u\|^2/2)$, which replaces $u$ by its projection,
then expanding and polarizing. A centered function invariant
under simultaneous $SO(3)$ color rotations has neither constant
nor linear component, since the color vector has no invariant
direction. Therefore
$$
  \sup_{H\text{ centered singlet},\ \|H\|_2=1}
       \|E[H(F_A)\mid F_S]\|_2 = \rho^2.                         \tag{2}
$$
For equality choose a unit top right singular vector $u$ of $K$
and use $(\sum_{a=1}^3 X_a(u)^2-3)/\sqrt6$. The output is
$\rho^2$ times the corresponding left observable if $\rho>0$.
In particular a single spatial singular direction can carry
a singlet even when every second minor of the one-color map
vanishes. This is the reason to retain the symmetric square.

## 2. The pair and its two rates

For plaquettes $p,q$ in the central portion of a cube, put
$W_p=|F_p|^2-E|F_p|^2$ and $H=W_p W_q-E[W_p W_q]$.
Here $r=1+\operatorname{dist}_\infty(p,q)\lesssim R$ and the outer
data are at distance at least a fixed multiple of $R$. Wick
ordering (colons) gives exactly
$$
 H=4P_{pq}\sum_a :F_p^a F_q^a:
             +\sum_{a,b} :(F_p^a)^2 (F_q^b)^2: .                \tag{3}
$$
The double contraction is the subtracted mean. Each surviving
leg gets projected on the **same** outer data. The norm of one
projected leg is at most $CR^{-2}$ by the interior bound.
Thus
$$
              \|E[H\mid F_S]\|_2
                  \le C(r^{-4}R^{-4}+R^{-8}).                 \tag{4}
$$
The first term is a contraction inside the pair. Treating the
two plaquette responses as independent would lose this term.

For a check let $M$ be the one-color covariance of the two
conditional means, with entries $u=M_{pp},v=M_{pq},w=M_{qq}$.
The squared norms of the two orthogonal outputs in (3) are
$$
  48P_{pq}^2(uw+v^2),\qquad 36(u^2w^2+v^4)+48uwv^2 .
$$
They can also be obtained with two independent interiors
sharing the boundary. Their cross covariance is $M$.

[check_tensor.py](check_tensor.py) uses the boundary surface of
an $n^4$ vertex cube. Fixing the tangential boundary potential
is equivalent for curls to fixing the boundary curls, since the
surface is simply connected. The residual covariance is the
projection onto curls of edges with tangential boundary value zero.
Subtract it from the free projection to get $M$. For parallel
01 faces the projection kernel sums the spectral multiplier
$(\lambda_0+\lambda_1)/\sum_i\lambda_i$ in the product basis.
This follows from $d\Delta_1^{-1}d^*$ on the complement of the
kernel, where $\Delta_1$ is the one-cochain Laplacian. The free
edge and vertex modes are respectively sine and cosine, and
the fixed case uses cosine and sine on the interval of length
$n-1$. The script compares both kernels with dense curl SVDs
at $n=3,4$ and checks the formulas via replica cumulants.
For gap one the norms of the second and fourth terms scaled by
$n^4,n^8$ respectively are as follows.

| Side | Second | Fourth |
|---:|---:|---:|
| 8 | 1.550 | 57.56 |
| 16 | 1.138 | 31.14 |
| 32 | 1.030 | 25.54 |
| 64 | 0.990 | 23.58 |

These are finite Gaussian calculations. They do not simulate
the Wilson law or infer a mass from a fit.

## 3. A finite Wilson transfer with a scale cutoff

Use the isotropic four-dimensional SU(2) Wilson torus, side
$L\ge n^2$, $n=\lfloor\beta^{1/64}\rfloor$, as in patch.md.
Take $8\le R\le n/32$, and a vertex cube $B$ of side $4R$.
Let $S$ be its surface links and $Y$ all links other than those
touching a strictly interior vertex of $B$. Thus $S\subset Y$.
For a gauge-invariant function $H$ of internal links of a
central subcube of side $k\le R$, $|H|\le1$, we claim
$$
 \|E_\mu[H\mid Y]-E_\mu H\|_2
 \le C\left[(k/R)^4+R^2\sqrt{\log\beta/n}\right].              \tag{5}
$$
The same proof works when the subcube has clearance at least
$R$ to the surface. This is a bound for bounded inputs against
arbitrary unit $L^2$ exterior tests. It is not a maximal
correlation estimate for unbounded Wilson inputs.

**A common local comparison law.** Use the packing proof in
[patch.md §§2–4](patch.md#4-spending-the-boundary-budget-only-once)
in an auxiliary box of side $n$. Pack $J\gtrsim(n/R)^4$ copies
of $B$ away from the auxiliary boundary by at least $R$.
Include a tree of each copy in the ambient tree. Within each
copy first include disjoint spanning trees of the surface
and inner subcube, then complete to a tree. Use a common
translated prescription, with the ambient root outside the
copies. On the good chart $G$ of patch.md the distribution of
all the scaled chord coordinates and independent frames under
the Wilson marginal conditioned on $G$ has relative entropy to
the free Gaussian and its frames at most $Cn^3\log\beta$.
Indeed this follows from (2) and (4) there by splitting at
$G$, since $\pi=\mu(G^c)\le Cn^{-3}\log\beta$.

For each copy, its raw links are functions of the local
linear curls and local frames. Apply the whitened projection
entropy bound (6) of patch.md and data processing. The same
bound including the disjoint independent reference frames
follows by the entropy chain rule. Given all Gaussian coordinates
in the reference, the frame benchmark is product, and conditioning
on fewer coordinates only decreases averaged divergence to it.
Consequently at least one copy has
$$
 D_{\rm KL}(\nu\Vert\gamma_B)\le C R^4\log\beta/n=:e,          \tag{6}
$$
where $\nu$ is its good-branch raw marginal and $\gamma_B$ the
image of the ambient free Gaussian with frames under the tree
map, exponentiating chords at scale $1/\sqrt\beta$. The reference
may depend on the copy position. All the Gaussian estimates hold
uniformly there. Translation invariance identifies the **full**
Wilson marginal on the chosen copy with the desired one, namely
$(1-\pi)\nu+\pi\nu_{\rm bad}$. No invariance of the good branch
alone is used.

Under $\gamma_B$ an invariant inner function is a color singlet
of the inner linear curls. Tree gauge removes the frames, each
inner chord is a linear circulation filled within the subcube
before exponentiation, and common color rotation is conjugation.
Every surface chord likewise has a filling by surface faces,
because the boundary of the four-cube is a cubical three-sphere.
Thus the raw surface data are functions of the surface curls and
independent frames. Equation (2) applies by further projection.

**Stability under (6).** For any $|H|\le M$ with $M>0$ one has the identity
$$
 \operatorname{Var}(E[H\mid S])
   =\sup_{|g(S)|\le 2M}\{2E[(H-c)g]-E[g^2]\}-(EH-c)^2
$$
for any $|c|\le M$. One can also compare the square roots
directly. Take $c=E_{\gamma_B} H$. By conditional Pinsker and
the entropy chain rule the two conditional means differ in
$L^2(\nu_S)$ by at most $M\sqrt{2e}$. For
$h=|E_{\gamma_B}[H\mid S]-c|^2/(4M^2)$ the entropy inequality
gives $E_\nu h\le e+(\exp(1)-1)E_{\gamma_B}h$. By Jensen with
the chart indicator revealed, the bad branch adds at most
$4M^2\pi$ in squared error around $c$. Hence
$$
 \|E_\mu[H\mid S]-E_\mu H\|_2
 \le C\|E_{\gamma_B}[H\mid S]-c\|_2+C M(\sqrt e+\sqrt\pi).  \tag{7}
$$
The Wilson Markov property equates its surface and exterior
predictions since no plaquette contains both an interior link
and an exterior link off the surface. This proves (5).

### A sharper estimate for an actual pair

For this part take dyadic torus side $L$ to simplify the
chessboard tail estimate. Put $Z_p=\beta(1-\operatorname{Re}U_p)$
with real half trace, $D_p=Z_p-E_\mu Z_p$, and
$H=D_pD_q-E_\mu[D_pD_q]$. For two plaquettes in the central
subcube of side $R$, we obtain
$$
 \boxed{\displaystyle
 \|E_\mu[H\mid Y]\|_2\le C\big[r^{-4}R^{-4}+R^{-8}
       +(\log\beta)^2 R^2\sqrt{\log\beta/n}\big].}            \tag{8}
$$

1. **Truncation.** On a dyadic torus put one plaquette
   strictly inside a cell of side four. Repeated site reflection
   Cauchy–Schwarz replicates $\exp(Z_p/2)$ into all
   $m=(L/4)^4$ cells. The site seams condition on the common
   spatial links, so the two half integrals form an ordinary
   square. Starting with a single tile, double each occupied
   block into blanks across its outer face until it fills
   the torus, taking the square root at each step.
   The copies occupy distinct plaquettes. Hence
   $E_\mu e^{Z_p/2}\le (\mathcal Z_{\beta/2}/\mathcal Z_\beta)^{1/m}
   \le \beta^C$, where weights use the nonnegative action.
   The last inequality restricts all links to a ball of
   radius $1/\sqrt\beta$ for the denominator. Thus clipping at
   $C_*\log\beta$ costs $O(\beta^{-10})$ in fourth norm for
   sufficiently large fixed $C_*$.
2. **Reference variables.** Under $\gamma_B$ the clipped $Z_p$
   differs in fourth norm from $|F_p|^2/2$ by $O(n^{-8})$.
   Indeed on the ambient chart the per-plaquette Taylor
   remainder is $O(n^{24}/\sqrt\beta)$ by patch.md, and the
   Gaussian chart tail is exponentially small in $n^6$.
   The Gaussian face has bounded covariance, so its squared
   norm tail above the clipping level costs at most the claimed
   error after increasing $C_*$. The same holds for $q$.
   By (6), Pinsker and the bad-branch mass,
   $|E_\mu Z_p-E_\gamma[|F_p|^2/2]|$ is bounded by
   $C[(\log\beta)(\sqrt e+\pi)+n^{-8}]$, where the second
   expectation means the underlying Gaussian one.
3. **Contraction.** Apply (7) to the product of the two
   clipped variables, each centered by the original Wilson
   mean, so $M=O((\log\beta)^2)$. By the preceding fourth-norm
   bounds and Hölder, the centered reference product differs
   from one quarter of (3) in second norm by at most
   $C[(\log\beta)^2(\sqrt e+\pi)+n^{-8}\log\beta]$.
   Conditional expectation contracts that error. Apply (4)
   and undo Wilson clipping in second norm. This proves (8).

For example $R\le n^{1/21}$ makes the error $o(R^{-8})$
as $\beta\to\infty$. The exponent is extremely conservative.
Along logarithmic running this reaches only a power of a
logarithm of the inverse mesh. The earlier patch estimate
controls information at a much more distant cut. Equation (8)
resolves the two distances at a closer cut for a specific
observable. Neither result can be iterated by assuming the
blocked Wilson action is unchanged.

## 4. How much extension would actually suffice?

Here $a$ is the physical mesh. Resume the setup of
[walls.md §§3 and 7](walls.md#7-products-at-distant-locations),
including a separated bounded witness, the one-stencil estimate
(3) there, and the interior plaquette estimate at
$s=a^{-3/4+o(1)}$. The bound (8) used scaled variables. We return to the **unscaled**
$D_i=\operatorname{Re}U_i-E\operatorname{Re}U_i$ in this section.
Set $R=100s$ rounded to lattice units. For $K<r\le 10s+1$,
$K$ a large fixed integer, choose the cube of §3 around the
pair with the witness and the pin outside. It suffices to have
$$
 \|E[D_iD_j-E(D_iD_j)\mid Y_{ij}]\|_2
                    \le a^{-o(1)} R^{-3}r^{-2}.                \tag{9}
$$
This is **open** at this $R$. The comparison of powers with
(8) is favorable, but its error is uncontrolled, and the
finite-volume schedules need not be the same. No claim that
the construction source hypotheses imply (9) is being made.

**Counting pairs.** Per shell of separations $[r,2r)$ there
are $O(a^{-4}r^4)$ pairs at fixed period. The sum of squared
bounds in (9) is at most $a^{-4-o(1)}R^{-6}=a^{1/2-o(1)}$
including logarithms. Beyond that range use (10) of walls.md
with two anchors and the common time seams. The sum is
$O(a^{-8}a^{9+o(1)})$. Both estimates use exterior data
containing or screening the pin and bounded witness. For a
coefficient $c(P_{\rm raw})$, Cauchy–Schwarz therefore costs
only its second norm times twice the witness bound times the
corresponding response. Centering the pair costs nothing in
the pairing with the conditionally centered witness.

**Mixed coefficients.** We supply a detail needed even if (9)
is proved. The two scales of tests cannot simply be combined
by adding their projection bounds. Write
$$
  G=J+\sum_{i<j,\ r_{ij}>K} c_{ij}D_iD_j .
$$
Here $J$ is an arbitrary polynomial sum of fixed degree and
local support diameter at most $K+4$ in lattice units, with
one qualification for separating the coefficients. It is a
sum of terms of diameter at most $K/2$ and close plaquette
products $r_{ij}\le K$ (and constants). Take $K\ge100$.
Expand $J$ in the product Haar basis and group identical
terms as in walls.md (5). All coefficients may depend on
the raw pin. We claim on the good pins
$\sum_i |E[D_i\mid P_{\rm raw}]|^2\le1$ that
$$
 \sum_{i<j,\ r_{ij}>K}|c_{ij}|^2+
 \sum_{\alpha\ne 0}|J_\alpha|^2
      \le C\beta^C E[|G|^2\mid P_{\rm raw}].                    \tag{10}
$$
The good-pin condition has probability tending to one by
the single-plaquette estimate.

* Use the independent-link projection sum in step 1 of
  walls.md (11) for one and two links. Its proof needs only
  bounded support cardinality per monomial, also true of $J$.
  For each distant pair choose one edge per face. The chosen
  edges are at distance at least $K-3$. All terms of diameter
  at most $K/2$ drop out of the two subtractions. Close
  products straddling the two edges may survive, but the
  two-neighborhood Haar comparison of step 2 there makes
  distinct face choices orthogonal. In particular no close
  product contributes to the selected distant coefficient.
  This controls the first sum, even without the good-pin
  restriction.
* For each single edge $e$ apply its subtraction $\Delta_e$.
  Temporarily omit from this difference all distant pairs
  touching $e$ with $K<r_{ij}\le 4K$. There are only $O_K(1)$
  of them per edge. The sum over edges of the squared error
  is bounded by a constant times the first sum in (10), by
  boundedness of $D$ and bounded incidence per pair.
  Every remaining nonlocal contribution touching $e$ is
  now a plaquette through $e$ times a factor outside its
  $2K$-neighborhood. Every local term touching $e$ lies
  inside that neighborhood.
* Apply the single-edge conditional variance comparison
  followed by the neighborhood Haar comparison of walls.md
  §3b. For the retained difference this bounds the sum of
  squared Haar coefficients touching $e$, with the far
  variables still fixed, by the conditional squared cost
  times $C\beta^C$. Average the coefficients over the
  exterior at the fixed pin and use Jensen. The result is
  $J_\alpha$ plus contributions from faces $i$ through $e$
  proportional to $\sum_{j:r_{ij}>4K}c_{ij}E[D_j\mid P_{\rm raw}]$,
  using symmetric indexing. These contributions have total
  squared norm at most a constant times the first sum by
  the good-pin condition, fixed Haar norms and bounded
  incidence. Sum over $e$ to obtain (10).

Apply (10) to the bounded witness pairing on good pins,
use the counts above and the local estimate in walls.md §3,
and discard bad pins by Cauchy–Schwarz against $G$ itself.
The same reflected approximation limit proves (2) of walls.md
for this whole mixed class, conditionally on the specified
inputs.

**What that buys.** This includes every polynomial of total
degree at most nine in the window links with pin-dependent
coefficients. Gauge-average before estimating. Each connected
component of a monomial is bounded in diameter, and a tree
component averages to a constant. Each nonconstant component
uses at least four degrees. Odd total degree in a component
vanishes under the center gauge on one bipartite class of
its vertices (the small graph cannot wrap around the torus).
Two nonconstant components thus both have degree four. Each
is a square traversed once. The unique invariant pairing of
two fundamental SU(2) factors at each bivalent vertex gives a
multiple of its trace, also for reversed edges by duality.
After centering, this is precisely the mixed class above.
Gauge averaging contracts the norm and preserves the pairing.
The same conclusion holds with independent observation noise
by averaging the noise first. This remains a finite-degree
test even if (9) is established.
