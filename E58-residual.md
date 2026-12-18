# E58. Matching parity cancels the entire widening series below degree 3L

[Parity split](E57-parity.md) · [Winding](E54-winding.md) · [Independent check](check_residual.py)

Use E57's gain convention, $L\ge2$ with the parallel bonds retained
at length two. Allow separate couplings $h=\beta_x/3$, $t=\beta_y/3$.

**Result.** The Taylor series of $S_2$ is divisible by $h^L t^{2L}$.
At equal coupling,
$$
 S_2=c_L(\beta/3)^{3L}+O_L((\beta/3)^{3L+1}),\qquad
 c_L=2L^2\left[10L-6-4\left\{\binom{2L-1}L+
 \sum_{j=1}^L\binom{j+L-2}j(3/5)^{L-j}\right\}\right]<0 .
$$
The first three values are $-176/5,-18936/25,-804928/125$.
For $L\ge3$ the first binomial alone suffices by induction.
In particular $S_1$ reproduces **all** the coefficients of $B_1$
through degree $3L-1$. At fixed $L$, $S_1$ vanishes as
$\beta\to\infty$ by E57 and $B_1$ has a strictly positive limit
by E50. Thus the residual changes sign. This result does not
bound its largest positive excursion.

## 1. Count cuts before expanding the ratio

Give every base cut its own coupling, shared across both sheets.
For each of the two partition functions, missing a horizontal
bond layer (one cut transverse to $x$) makes the horizontal
twist removable by change of variables. Missing a vertical bond
layer makes the two partition functions identical as functions
of the twist. Move the vertical seam to that layer by sheet swaps
or by sign changes. These facts apply also to their log ratio.
All logs are analytic near zero since the normalized constant
term is one.

In the matched partition function the sum over the common sign
projects onto even total multiplicity across the vertical seam.
The parity is the same across each vertical cut by flipping spins
on a row. On the double cover the two preimages of any vertical
cut have equal parity by the same argument, hence even sum.
These even powers are preserved under taking logs. Consequently
a nonzero curvature monomial requires at least one horizontal
bond on each cut and **two** vertical bonds on each base cut.

## 2. An exact coefficient at arbitrary vertical coupling

Let $C_\tau$ be the matrix of dot correlations in one vertical
chain of length $L$, with seam sign $\tau=\pm1$, and $C_d$ the
periodic matrix at length $2L$. Write $z_\tau$ for the single-chain
partition function divided by $i_0(3t)^L$, and put
$w_\tau=z_\tau^{2L}/(z_+^{2L}+z_-^{2L})$.

At degree $L$ horizontally exactly one edge crosses each cut
in a twist-dependent term. Each column contributes a two-point
tensor $C_{ij}\delta_{ab}/3$ by rotational invariance, including
when both ends are at the same site. Contract around the ring
to get $(1+2\cos\alpha)\operatorname{tr} C^L$ as coefficient
of $h^L$ in the log, up to angle-independent terms. At fixed sign
the two replicas are independent. Their zero-horizontal-coupling
weights suffice because lower coefficients have zero curvature.
It follows that
$$
 [h^L]S_1=2w_-(\operatorname{tr} C_-^L-\operatorname{tr} C_+^L),
 \qquad
 [h^L]S_2=\operatorname{tr} C_d^L-
                  2\sum_\tau w_\tau\operatorname{tr} C_\tau^L.       \tag{1}
$$

For every $t>0$ the first coefficient is negative. To see this,
the untwisted $m$-bond kernel $F_m(z)$ is strictly increasing in
the endpoint dot product $z$. Start with the exponential. For
the induction compare two terminal points by reflecting the
integration variable across their bisector plane. On the half
closer to the preferred terminal point both kernel differences
have the same strict sign in the interior. For separation
$0<r<L$ the dot density is proportional to
$F_r(z)F_{L-r}(\tau z)$. Changing either increasing factor in the
periodic density to its reflected version strictly lowers the mean
by monotone likelihood ratio. Reflecting $z$ also bounds the
negative of the antipodal mean. Hence $|(C_-)_{ij}|<(C_+)_{ij}$
off the diagonal, and tracing the products gives the claim.

There is no such uniform sign for the second coefficient.
As $t\to\infty$, $C_+$ and $C_d$ tend to all-ones matrices,
$w_-\to0$ by the positive cost of the antipodal chain, and
$[h^L]S_2\to(2^L-2)L^L>0$. This takes the horizontal coefficient
first. It gives no uniform approximation on the isotropic line.

## 3. Extract the first vertical power

Let $b_j=i_j(3t)/i_0(3t)$ be the normalized spherical Bessel
eigenvalues. Then $b_0=1$, $p=b_1=t+O(t^3)$,
$b=b_2=(3/5)t^2+O(t^4)$, $b_j=O(t^j)$. The Legendre recurrence
for multiplication by $z$ in the preceding dot density gives
$$
 z_\tau=\sum_{j\ge0}(2j+1)\tau^j b_j^L,\qquad
 z_\tau C_\tau(0,r)=\sum_{j\ge0}(j+1)\tau^j
 (b_j^{L-r}b_{j+1}^r+\tau b_{j+1}^{L-r}b_j^r),\quad 0\le r<L .
$$
The seam makes this a signed circulant. For $e^{ikL}=\tau$,
summing the geometric series gives the eigenvalue
$$
 C_\tau(k)=z_\tau^{-1}\sum_{j\ge0}(j+1)
 (\tau^j b_j^L-\tau^{j+1} b_{j+1}^L)P_{b_{j+1}/b_j}(k),
 \qquad P_s(k)=\sum_{n\in\mathbb Z}s^{|n|}e^{ink}.
$$
Use the union of the two grids for $C_d$. Set $P=P_p$,
$D=2P_{b/p}-4P$, $F=3P_{b_3/b}-2P_{b/p}-5P$.
Through order $2L$ in $t$ the expansions read
$$
 C_\tau=P+\tau p^L D+b^L F-3p^{2L}D,\quad
 C_d=P+p^{2L}D,\quad 2w_\tau=1+6L\tau p^L .
$$
Here $D,F$ have constant terms $-2,-4$. Let brackets average
over the $2L$ modes using $\tau=e^{ikL}$. Put
$A=\binom{2L-1}L$, $B=\sum_{j=0}^L\binom{j+L-2}j(3/5)^{L-j}$.
Then
$$
 \langle\tau P^L\rangle=2A t^L+O_L(t^{L+1}),\qquad
 \langle\tau P^{L-1}D\rangle=(4B-8A)t^L+O_L(t^{L+1}).
$$
Indeed the sign selects frequencies $L\bmod 2L$. The first
terms come from $\pm L$ with all summands of the same weak sign.
Counting compositions gives $A$ for $L$ identical factors and
$B$ when one factor has parameter $b/p$.

By (1) divide the residual coefficient by $2L$ and average
$C_d^L-2w_\tau C_\tau^L$. At order $t^{2L}$ this gives
$$
 -2L-\left[L(4B-8A)-4L(3/5)^L+6L+2L(L-1)+6L(2A-2L)\right],
$$
which yields $c_L$ above. The same averages in the first part
of (1) give $[h^Lt^L]S_1=-2L[\binom{2L}L-2L]$, as required by E54.

Run `python3 -B -W error check_residual.py` with mpmath installed.
It computes the rational coefficients and checks (1) independently
using position-space convolution with 210-digit arithmetic at
$t=10^{-8}$ through $L=10$. This numerical check of the algebra
uses a finite Legendre cutoff. The series proof uses no cutoff.
