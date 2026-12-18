# E54. Widening detects simultaneous winding

[E48 pairing](E48-loops.md) · [E50 notation](E50-helicity.md) · [E53](E53-strips.md) · [Checks](check_winding.py)

We audit Neon's proposed plateau and folded correlation routes.
Take the twisted direction horizontal with length $L$, and width
$W$ vertical. Use the gain convention
$B_1=K(L,2L)-K(L,L)=-A$ and $t=\beta/3$.
A width gain has to be subtracted from the parallel loss.

**Results.** For each fixed $L\ge2$ the first nonzero term is
$$
 B_1=-2L\left[\binom{2L}L-2L\right]t^{2L}+O_L(t^{2L+1}).       \tag{1}
$$
The pointwise inequality suggested for row currents fails already
near zero coupling. For all sizes and $0<\beta\le1/2$, we get
$B_1<.047<1/18$ and, for even $L$, $L C_L(L/2)<.029$.
These results leave the crossover open. The high-temperature
region is independently controlled by E51.

## 1. What the spectral folding does

Define $\mathcal A_y=\sum_x n_{x,y}\times n_{x+1,y}$,
$C_W(r)=\beta^2\langle\mathcal A_0\cdot\mathcal A_r\rangle/(3L)$.
Use E50's diamagnetic term $D_W=(2\beta/3)\langle n_0\cdot n_{e_1}\rangle$,
so $K(L,W)=D_W-\sum_{r=0}^{W-1}C_W(r)$. Transfer vertically.
Write $p_i=\lambda_i^L/\sum_j\lambda_j^L$, $P=\sum p_i^2$ and
$M_{ij}=\beta^2\sum_a|(\mathcal A^a)_{ij}|^2/(3L)$. Then
$$
 C_L(r)-C_{2L}(r)-C_{2L}(r+L)
 =\sum_{ij} M_{ij}p_i^{1-r/L}p_j^{r/L}
       \left(1-\frac{p_i+p_j}{P}\right).                      \tag{2}
$$
Indeed the two doubled terms multiply the original term by
$p_i/P$ and $p_j/P$. The normalized factor can be less than
one. For example $p=(.8,.12,.08)$ gives $.2/.6608$ on the last
two states. The geometric-sum enhancement alone loses the trace
normalization. Positivity of each correlation follows directly.

The constant-in-$r$ part consists of **all equal-eigenvalue
blocks**, including matrix elements between distinct basis vectors.
A real parity basis can move weight away from the diagonal. The
midpoint additionally contains nondegenerate transitions. In
particular the full constant part times $L$ is bounded above by
$L C_L(L/2)$ for even $L$. There is no equality in general and
the momentum assignment of the plateau requires further input.

## 2. Cancellation by support, before taking bounds

Give horizontal bonds in row $y$ an angle $a_y$ around a common
axis. For $r\ne0$ the mixed log derivative at zero is
$L C_W(r)$ by rotation invariance. A common horizontal twist
$\theta$ uses $a_y=\theta/L$ in every row. Its negative log
curvature times $L/W$ gives $K$.

Use a separate formal coupling per bond and expand $\log Z$ at
zero. Every nonzero monomial has connected support by independence
and even multiplicity degree at each vertex by spin inversion.
This holds also after angle derivatives. If the support misses
a vertical cut (all bonds between some consecutive rows), it
lifts to two translates on the double cover with identical
coefficient. To count only once one may choose the first
missing cut on the base. Conversely a connected cover monomial
whose projection misses a cut arises this way. The two translates
cancel against $L/W$ in the normalized comparison. For the
row comparison one sums over both lifts of the second marked
row and fixes the first. Equivalently differentiate with both
angle patterns repeated on the doubled torus, then divide by two.

For the common twist a support missing a horizontal cut also gives
zero curvature, by rotating the twist to that cut. A remaining
base graph must therefore have at least one bond across each cut
in **both** directions. This costs at least $2L$ powers. On the
cover every vertical base cut must occur too. At order $2L$
there would be just $L$ vertical edges covering all base cuts.
This is impossible on the cover. An Euler circuit would cross each
base cut exactly once, hence have vertical displacement $\pm L$
on the universal cover, incompatible with closure modulo $2L$.

On the base at order $2L$ each cut is used once. An Euler circuit
winds once each way in absolute value, so all horizontal steps
have a common sign, as do all vertical steps. The only way to
revisit a vertex before closure is to traverse an entire straight
ring, in which case the support is two straight rings meeting at
one vertex. Their connected coefficient vanishes. Conditioning
on the common spin, the integrated untwisted vertical ring is
constant by rotational invariance, so the moment factors exactly
and cancels in the logarithm.

For the remaining simple circuits, fix horizontal orientation
positive. There are $L^2$ origins, two vertical signs and
$\binom{2L}L-2L$ admissible step words, excluding the cyclic
blocks of $L$ identical consecutive steps. Divide by $2L$ starts
per circuit. The simple-cycle coefficient by sphere integration
is $t^{2L}(1+2\cos\theta)$ since every vertex has degree two.
This proves (1), including the sign. Period two uses distinct
parallel bonds as throughout E47. The first coefficients for
$L=2,3,4$ are $-8,-84,-496$.

**Why the pointwise route fails.** For $L\ge3$ and $0<r<L$,
$$
 C_L(r)-C_{2L}(r)-C_{2L}(r+L)
       =4t^{L+2}+O_L(t^{L+3}).                               \tag{3}
$$
Now just two horizontal edges are required, one in each marked
row. At the first possible order the $L$ vertical edges wind
once, again impossible on the cover. The horizontal steps are
opposites on the same pair of columns. There are $2L$ simple
circuits (orient vertically upward, choose the starting column
at row zero and the first horizontal sign). Each carries
$t^{L+2}[1+2\cos(a_0-a_r)]$. The mixed derivative is $2t^{L+2}$
and the normalization divides by $L$. This proves (3).
In particular $C_{2L}(r)\ge C_L(r)$ cannot hold universally.
These vertical windings have zero total horizontal winding.
Their row contributions cancel exactly against the same-row
response in the common twist. This is why bounding terms
separately can lose $L-2$ powers of coupling.

## 3. Two nonperturbative high-temperature bounds

For a pairing loop in E48 write $w$ for its horizontal winding
and $h_y$ for the signed number of horizontal steps in row $y$,
with either orientation. Differentiating the trace of the
holonomy gives the exact identities
$$
 K(L,W)=\frac{2L}{3W} E\sum_{\ell}w_\ell^2,\qquad
 L C_W(r)=-\frac23 E\sum_\ell h_0(\ell)h_r(\ell)\quad(r\ne0).
$$
Absolute differentiation follows from exponential moments of
the total bond count. The next estimates use the E48 marked-loop
bound $3t^j/(2j)$ per oriented rooted walk of length $j$.

**Stiffness.** For $t<1/4$, bounding the first identity by walks
gives
$$
 K(L,W)\le\frac LW\sum_{k=0}^{W-1}
 \frac{2e^{-L\gamma_k}}{(1-e^{-L\gamma_k})^2},
 \quad \cosh\gamma_k=\frac1{2t}-\cos(2\pi k/W).               \tag{4}
$$
Indeed the walk sum times $W/L$ is the second derivative at
zero of $\log\det(I-tA_\theta)$ for adjacency with a unitary
horizontal twist. Each walk in the trace has phase $e^{i w\theta}$.
Factoring over horizontal roots gives the log of
$\cosh(L\gamma_k)-\cos\theta$ up to a constant.
For $\beta\le1/2$, $e^{-\gamma_k}\le2-\sqrt3<.27$.
For $L\ge4$, replacing every mode by this maximum gives
$2L(.27)^L/(1-(.27)^L)^2<.044$, decreasing. For $L=3,W=6$
at the endpoint (4) is $9103/194400<.047$ by the triple-angle
formula. Subtracting $K(L,L)\ge0$ suffices.

**Midpoint.** On the square replace $|h_0 h_r|$ by the number
of ordered choices of two horizontal steps in the respective
rows. Root at the first marked step, canceling $j$. The factor
$(2/3)3/2$ is one. After deleting the two marked steps the
remaining arcs are counted by $G=(I-tA_0)^{-1}$. Summing over
origins and four direction choices, Cauchy–Schwarz on translated
columns gives
$$
 L C_L(r)\le 4Lt^2\sum_x G(0,(x,r))^2 .
$$
Fourier transform horizontally. At $r=L/2$ the vertical Green
function for mode $k$ is
$[2t\sinh\gamma_k\sinh(L\gamma_k/2)]^{-1}$ by the periodic
geometric series. Thus the right side is
$\sum_k[\sinh\gamma_k\sinh(L\gamma_k/2)]^{-2}$.
For even $L\ge4$ it is at most
$4L(.27)^L/[3(1-(.27)^L)^2]<.029$. At $L=2$ the row current
vanishes identically.

**Length two for the stiffness bound.** Write $g(v)$ for the
two-point dot product with the origin. At $L=2$ only $D_W$
remains. For $v\ne0$, $g(v)\le t\sum_{u\sim v}g(u)$,
counting repeated neighbors. To see this, integrate the spin
at $v$ with neighbor sum $F$. Its unnormalized mass is
$\sum_{k\ge0}\beta^{2k}|F|^{2k}/(2k+1)!$. The unnormalized
first moment replaces each summand by itself times
$\beta F/(2k+3)$. Replacing that coefficient by $\beta/3$
increases the integral after dotting with the origin, since
every monomial in $|F|^{2k}F\cdot n_0$ integrates nonnegatively
by the positive pairing expansion on the remaining graph.
The maximum principle now gives $g(v)\le G(0,v)/G(0,0)$,
the generating function of walks first hitting zero. For
$2\times4$ the latter at $v=e_1$ is $39/101$ at $t=1/6$
by direct Fourier summation. At smaller $t$ it is at most
$2\beta(39/101)$ since at least one step is required.

On the $2\times2$ square the direct doubled edge alone gives
a lower bound $\coth(2\beta)-1/(2\beta)$. Indeed the other three
doubled edges form a path whose integrated weight increases
with the endpoint dot product. For two edges this follows by
integrating the middle spin. To add another edge, compare two
endpoints by reflecting the integration variable in their
bisector plane. Pairing the two hemispheres gives the product
of two differences with the same sign. Increasing reweighting
increases the mean dot product. The lower bound is at least
$2\beta(14/45)$ for $2\beta\le1$, e.g. from
$\coth z-1/z=2z\sum_{n\ge1}(\pi^2n^2+z^2)^{-1}\ge z/3-z^3/45$.
Consequently the gain is below $.026$ at length two.

## 4. Anisotropy check

Use horizontal coupling $\beta$ and vertical coupling $\gamma\beta$.
In E50 replace $x+y$ by $x+\gamma y$ throughout the denominators.
Neon's finite ratios at $L=32$ reproduce. But taking first
$\beta\to\infty$ at fixed $\gamma,L$, then $\gamma\to\infty$,
only the vertical zero mode survives and
$$
 \lim_{\gamma\to\infty}\lim_{\beta\to\infty}B_1
 =\frac{2(L-1)+(L-1)(L-2)/3}{6L^2}
 =\frac{(L-1)(L+4)}{18L^2}.
$$
Here $\sum_{j=1}^{L-1}\cot^2(\pi j/L)=(L-1)(L-2)/3$.
For $L=32$ the limit is $.060546875$, strictly **above** $1/18$.
Only the subsequent large-size limit equals $1/18$.
Thus unrestricted anisotropy fails. This does not require exact
isotropy as a logical hypothesis for a narrower class of couplings.
