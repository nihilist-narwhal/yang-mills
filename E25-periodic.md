# E25. How one nearly constant loop remembers its partner

[Pairing test](E21-pairing.md) · [Detector tail](E24-detector-tail.md) · [Checks](check_periodic.py)

Take SU(2) Wilson theory with normalized Haar links on a **fixed**
periodic four-dimensional box of lengths $L=(s,L_1,L_2,L_3)$, all at
least two, with even $s$. Write $V=L_1 L_2 L_3$, $N=sV$ and
$S=\sum_p(1-\operatorname{Re}P_p)$ in unit quaternion notation,
one positive plaquette per site and coordinate pair. Let
$Z_L=\int e^{-\beta S}$ and $B=Z_{(2s,L_1,L_2,L_3)}/Z_L^2$.
The shift by one per plaquette cancels in this ratio.

**Result.** At weak coupling, with every length fixed,
$$
 B\sim\frac{\sqrt\pi}{\beta^{3/2}\log\beta}
 \left(\frac{s^3}{V}\right)^{3/2}
 \prod_{k\ne0}\tanh^6(s E_k/2),\qquad
 \cosh E_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/L_i).                 \tag{1}
$$
Here $k$ runs over the spatial Fourier grid. Even after projection
onto zero electric center flux the purity tends to zero.

On one spatial winding line with holonomy $H$, measure
$D=1-(\operatorname{Tr}H/2)^2$, a center-invariant affine function
of the adjoint trace. Keep both near slices and give the observer
only $D+\beta^{-a}G$ on each far slice, with independent standard
normal errors. For fixed $a\ge0$ the measured pairing defect satisfies
$$
 \boxed{\displaystyle\lim_{\beta\to\infty}\Delta_{\rm obs}
       =1-(1-2a)_+^2.}                                      \tag{2}
$$
An exact reading gives limiting defect one. Although $D\to0$ in
probability, its logarithmic scale is random and shared. Resolving
one winding **sign** gives only $1/2$, all three give $7/8$.

These statements test the small-box end of the [E21](E21-pairing.md)
proposal. They exclude a bounded lattice size along a weak-coupling
sequence. The needed growing lattice at bounded physical size is open.

## 1. Separate the flat variables without a saddle-point assumption

Fix a spanning tree in the cut-open box. Tree gauge leaves $3N+1$
independent Haar variables before tilting. Edges outside the tree
either stay inside the box or wrap one seam. Select one wrapping
edge per direction with value $h_i$. Write every other non-tree edge
as $y_e h_i$ on seam $i$ and $y_e$ off seams. There are $m=3N-3$
independent $y$ variables. Haar invariance gives product measure.
The four selected rooted loops have the usual coordinate windings.

For constants depending on the graph,
$$
 S\asymp\sum_e|y_e-1|^2+
          \sum_{i<j}|\operatorname{Im}h_i\times\operatorname{Im}h_j|^2 .
                                                               \tag{3}
$$
Indeed each $y_e$ and each commutator of selected loops is a
zero-winding word, hence a finite product of conjugated plaquette
relators and inverses in tree gauge. This uses the presentation of
the torus fundamental group by its two-skeleton. Chord distance
to one is conjugation invariant and subadditive, and
$|[h_i,h_j]-1|=2|\operatorname{Im}h_i\times\operatorname{Im}h_j|$.
Conversely replacing every $y_e$ by one leaves each plaquette
equal to one or a seam commutator. Use $|P-1|^2=2(1-\operatorname{Re}P)$.

Choose pivot $p$ maximizing $r=|\operatorname{Im}h_p|$. Ties have
zero measure. The sum of cross squares is comparable to $r^2$
times the sum of the other three perpendicular squares, relative
to the pivot axis $n$. Integrating the $y$ costs $O(\beta^{-3m/2})$
by (3). For $r\ge1/2$ the remaining integral costs $O(\beta^{-3})$
since two perpendicular coordinates of uniform $S^3$ have bounded
joint density on the unit disk. For $r\le\beta^{-1/4}$ the volume
is $O(\beta^{-3})$. The logarithm arises in between.

## 2. The logarithmic range and its coefficient

Take $\beta^{-1/4}<r<1/2$. Remove independent center signs from
the four $h_i$ to use the positive-real chart (the plaquette
action is unchanged). Set
$$
 r=\beta^{-\alpha},\quad
 \operatorname{Im}h_i=r t_i n+\frac{u_i}{r\sqrt\beta},
 \quad t_p=1,\quad u_p=0,\quad u_i\perp n,\qquad
 y_e=\exp(z_e/\sqrt\beta).
$$
Use the principal exponential chart. Each other $|t_i|\le1$ and
the pivot restriction tends to this whole cube almost everywhere
for $0<\alpha<1/4$. In imaginary coordinates the Haar density
per sign is $(2\pi^2)^{-1}(1-|v|^2)^{-1/2}$. The four-vector
Jacobian without this density is
$r^2 dr\,d\Omega(n)\,r^3 dt\,(r\sqrt\beta)^{-6}du$.
It contributes $\beta^{-3}\log\beta\,d\alpha$ times the remaining
measures. The exponential Jacobian for $y$ is bounded after taking
out $(2\pi^2)^{-m}\beta^{-3m/2}$. By (3) the rescaled integrand
is bounded by $C\exp[-c(|u|^2+|z|^2)]$.

Let $A$ be the ordinary oriented plaquette curl restricted to the
$m$ columns of the $y$ edges. Let $F_{ij}$ be the plaquette
cochain equal to one on the simultaneous $i,j$ seam and zero
elsewhere in all orientations. Then pointwise in this chart
$$
 \beta S\longrightarrow \tfrac12
 \left\|Az+2\sum_{i<j}F_{ij}\, n\times(t_i u_j-t_j u_i)\right\|^2. \tag{4}
$$
For $y=1$ use $h_i h_j-h_j h_i=2\operatorname{Im}h_i\times
\operatorname{Im}h_j$ and multiply by $h_i^{-1}h_j^{-1}$.
The scaled perpendicular-perpendicular term is
$O(\beta^{-1/2}/r^2)=o(1)$. The first derivative in $y$ tends
to ordinary curl. The chord identity proves (4) with no expansion
error from parallel components. Dominated convergence now applies.

The columns of $A$ span the full curl image without redundancy.
Indeed any link cochain is uniquely the sum of a rooted gradient,
four seam cochains times their coefficients and a cochain on the
$y$ edges. The first two summands span the kernel by the four
periods. Each $F_{ij}$ is closed with unit $ij$ period and the
other periods zero. Its orthogonal projection off the curl image
is constant $1/(L_iL_j)$ on $ij$ plaquettes and zero elsewhere,
by torus cohomology or discrete Fourier decomposition.

Integrating $z$ gives $(2\pi)^{3m/2}\det(A^*A)^{-3/2}$ times
the exponential of minus
$$
 2N\sum_{i<j}\frac{|t_i u_j-t_j u_i|^2}{L_i^2L_j^2}.
$$
Write $c(t)=\sum_i t_i^2/L_i^2$. For either perpendicular component
the three-variable matrix in this exponent has determinant
$8N c(t)^2$ by the rank-one determinant lemma applied to the
$p$ minor of $2N[cD_L-D_Ltt^*D_L]$, $D_L=\mathrm{diag}(L_i^{-2})$.
Integration of both components contributes $\pi^3/(8N c(t)^2)$.
The sum over pivots of $\int_{[-1,1]^3}c(t)^{-2}dt$ is $\pi^2 N$.
To see this, integrate $e^{-c(x)}$ on $\mathbb R^4$ by the largest
absolute coordinate $x_p=\pm b$ and put $x=x_p t$.
The radial integral including both signs is $2\int_0^\infty
b^3 e^{-b^2 c(t)}db=c(t)^{-2}$.

Let $Q$ be the product of the nonzero scalar graph Laplacian
eigenvalues. Then $\det(A^*A)=Q^2/N$. Here is a volume check.
The rooted gradients, seam columns and remaining coordinate columns
above form a unimodular matrix by tree elimination. The gradient
Gram determinant is $Q/N$ by the matrix tree theorem. The four
seam columns after removing gradients are orthogonal constants
with Gram determinant $\prod_i(N/L_i^2)=N^2$. The projected
remaining columns thus have Gram determinant $1/(NQ)$. Curl
squared on this orthogonal complement has determinant $Q^3$
by the three transverse polarizations at each nonzero momentum.
Multiplying gives the claimed identity.

Including $16$ sign choices, $4\pi$ axis area and interval length
$1/4$ gives the full asymptotic
$$
 Z_L\sim \frac{N^{3/2}}{8\pi^2 Q^3}
 \left(\frac{(2\pi)^{3/2}}{2\pi^2}\right)^{3N-3}
 \beta^{-(9N-3)/2}\log\beta .                                  \tag{5}
$$
At zero spatial momentum the time contribution to $Q$ is $s^2$,
and at nonzero $k$ it is $4\sinh^2(sE_k/2)$ by factoring the
time roots of unity. Thus $Q_s^2/Q_{2s}=(s^2/4)\prod_{k\ne0}
\tanh^2(sE_k/2)$. Substitution gives (1).

## 3. What two slices share

The dominated convergence proof also gives the joint limiting law in
the rescaled chart. The exponent $\alpha$ is uniform on $(0,1/4)$,
independent of the other limiting coordinates. The density in $t$
is absolutely continuous and each $t_i$ is nonzero almost surely.
Consequently for **each** selected coordinate
$-\log|\operatorname{Im}h_i|/\log\beta=\alpha+o_P(1)$.
The signs are independent fair coins by seam symmetry.

Every fixed coordinate loop of the same winding, transported to
the root along a tree path, differs from the selected loop by
$O_P(\beta^{-1/2})$ in chord distance. Indeed the word difference
is contractible and (5) gives tightness of $\beta S$ by
$E e^{\beta S/2}=Z_L(\beta/2)/Z_L(\beta)=O_L(1)$.
Thus opposite slices share all three signs with probability tending
to one. Their corresponding $D$ readings have ratio tending to
one in probability since the imaginary norm is much larger than
$\beta^{-1/2}$. In particular the variable
$W=-\log D/\log\beta$ converges in law to uniform on $(0,1/2)$.
For a finite sign record the two matching laws coincide on equal
near labels in the ideal shared-label experiment and have disjoint
support otherwise. The probability of any error in this experiment
tends to zero, also giving convergence in Hellinger distance.

For (2), condition the comparison on the two full near records,
which have the same joint law for both matchings. Denote the near
exponents by $W_1,W_2$. On $\min W_i>a+\epsilon$, both far signals
divided by the noise standard deviation tend to zero in probability
on this event. Replacing both by zero costs vanishing total variation
in the joint restricted laws, by the bounded Gaussian translation
distance and averaging over the unobserved signals. Hence this event
contributes its probability plus $o(1)$ to the affinity.

On $\min W_i<a-\epsilon$ and $|W_1-W_2|>\epsilon$, pair the larger
far reading with the larger near reading. The larger signal dominates
both the smaller one and the noise by diverging factors. The total
error on this event tends to zero. Splitting according to the decision
and applying Cauchy–Schwarz bounds the restricted affinity by $o(1)$.
The remaining event has limiting upper probability $O(\epsilon)$ by
independence and the continuous uniform law. Send $\epsilon$ to zero.
The same ordering test works for exact readings without a noise cutoff.

## 4. Check the neutral sector separately

Let $U_g$ implement spatial seam flips $g\in(\mathbb Z/2)^3$ on the
orbit space. These commuting symmetries preserve Haar and commute
with the transfer. For $g\ne0$,
$$
 R_g(s)=\frac{\operatorname{Tr}(U_g T^s)}{\operatorname{Tr} T^s}
 =\int\sqrt{J(x,y)J(x,gy)}\,dx\,dy\longrightarrow0 ,
$$
using the two half-kernels and the test of equality of a flipped
winding sign. This applies also at $2s$. Fourier projection shows
that **every** electric flux sector $\chi$ has weight
$p_\chi(s)=\operatorname{Tr}(\Pi_\chi T^s)/Z_s\to1/8$, so
$$
 B_\chi=B\,p_\chi(2s)/p_\chi(s)^2\sim 8B.
$$
In particular even a hypothetical perfect removal of flux sectors
leaves a diverging effective number $1/B_0$ of neutral states.
This is a trace statement. It does not identify individual energies.

For the thermal reference of E24 any center-invariant far record
has amplitude projection contained in the neutral sector, so
$\tau\ge 1-p_0(s)$. Thus a single exact invariant reading can have
$\Delta_{\rm obs}\to1$ and still leave a large projection error.
Matching two samples almost perfectly and capturing the whole
thermal state are different tasks.
