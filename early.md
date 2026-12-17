# At low precision, only electric plaquette scalars survive

**Update.** [scalar.md](scalar.md) and [nested.md](nested.md)
use a weaker tilt estimate with exceptional pins to control the
radial channel under specified ultraviolet hypotheses. They do
not require the all-pin version of (2) below.

Consider the [early observation test](flow.md#6-a-scale-by-scale-diagnostic)
on a simple cubic spatial graph with $V$ vertices, bounded degree
and girth at least four (including a large periodic cube).
Use quaternion $SU(2)$ links. A pin may be fixed throughout:
the lifted adjacent-pair law must be invariant under the same
vertex gauges on both slices, as in the pinned Wilson construction.
Work with a centered physical input $f$ of variance one, possibly
depending on the pin. The results hold for any square-integrable
invariant function of the pair. Average the conditional statements
over pins with their conditional variance weights as needed.

Write $S_e=X_e+Y_e$, $d_e=|S_e|^2=2+2s(X_eY_e^{-1})\in[0,4]$,
where $s(g)$ is the half trace. These are electric plaquette
scalars in temporal gauge. At unscaled precision $t$ observe
$O_e=\sqrt t\, S_e+N_e$ with independent standard four-dimensional
noises, and put $R_e=|O_e|$. Two results follow.

1. **Unconditional angular bound.** Uniformly in the underlying
   invariant law, at sufficiently small $t$,
   $$
    0\le \|E[f\mid O]\|_2^2-\|E[f\mid R]\|_2^2
            \le C(\exp(CVt^4)-1).                            \tag{1}
   $$
   The radial channel depends only on the $d_e$ and is independent
   across edges given those scalars. At fixed physical volume,
   $V=O(a^{-3})$ and $t=a\beta=O(a\log(1/a))$, so the angular
   term vanishes even in operator norm. This respects the order
   of limits. It makes no assertion uniform in physical volume
   at fixed cutoff.
2. **Conditional radial bound.** Write $m_e=E d_e$ at the fixed
   pin and $D_e=d_e-m_e$. Suppose for some $K\ge0$
   $$
     E\exp(\sum_e h_e D_e)\le
                \exp(K\sum_e h_e^2),\qquad |h_e|\le 10t^2.   \tag{2}
   $$
   Then with $\delta=\exp(C(1+K)Vt^4)-1$,
   $$
       \|E[f\mid R]\|_2^2\le 2\sqrt\delta+12\delta .           \tag{3}
   $$
   Thus $(1+K)Vt^4=o(1)$ uniformly in pins would even give
   $d(0,a)=o(1)$ for the interval cost of flow.md, stronger than
   required. At each fixed physical volume, it suffices for
   example that $K=o(1/(a\log^4(1/a)))$. The needed bound on
   the actual Wilson laws is **open**. Uniformity in the pin
   is a sufficient condition, potentially too strong. This
   estimate concerns the first precision only.

## 1. Proof of the angular bound

Introduce independent Haar vertex gauges for both slices
together. This does not change the joint law of $f$ and the
observation. Given the original latent pair and radii, these
gauges still have product Haar law since the radial likelihood
is unchanged. For fixed gauges the directions are independent
with density relative to uniform on the unit three-sphere
$$
 \ell_e(u)=\exp(h_e u\cdot w_e)/Z(h_e),\qquad
 h_e=\sqrt t\,R_e\sqrt{d_e},
$$
where $w_e$ is the unit direction after the vertex gauges.
At $d_e=0$ use the uniform density. Average the product over
gauges to obtain the angular likelihood $p$ for that latent
pair. The chi-squared divergence from product uniform is
$$
  1+\chi^2(p)=E_{g,g'}\prod_e(1+k_e),\qquad
  k_e=\int(\ell_e-1)(\ell'_e-1)\,du ,
$$
with two independent gauge choices. For each fixed set of other
gauges the average of $\ell_e$ over either incident gauge in the
first copy is 1 by transitivity. Thus every edge subset with a
degree-one vertex has expectation zero in the expansion. Every
remaining nonempty connected component contains at least four
edges. This uses the absence of triangles and parallel edges.

For $H_e=2\sqrt t R_e$ we have
$|k_e|\le b_e=4H_e^2 e^{4H_e}$ since
$|\ell_e-1|\le 2H_e e^{2H_e}$. Let $B(R)$ be the sum of
$\prod_{e\in F} b_e$ over all nonempty leafless edge sets.
It bounds $\chi^2(p)$ simultaneously for all latent pairs.
Conditional on any latent pair, the independent radii satisfy
$R_e\le |N_e|+2\sqrt t$, so $E[b_e\mid X,Y]\le Ct$ for
$t\le1$. A connected set of $j$ edges can be listed by a
walk of length $2j$ traversing its doubled edges. Thus there
are at most $V\Delta^{2j}$ such sets at degree bound $\Delta$.
Summing over unordered collections of components and discarding
disjointness after taking expectations gives
$$
 \sup_{X,Y} E[B(R)\mid X,Y]
       \le \exp\left(V\sum_{j\ge4}(C\Delta^2t)^j\right)-1.
$$

It matters that this estimate controls **unbounded** $L^2$ tests.
At fixed radii, for any two latent pairs let $p_i,p_j$ be their
angular likelihoods and $\bar p$ the mixture over the radial
posterior. The coefficient in the two-sample expression for
residual variance obeys
$$
 \int p_i p_j/\bar p\ \ge\ \left(\int\sqrt{p_i p_j}\right)^2
                              \ge 1-4B(R).
$$
The first step is Cauchy–Schwarz. For the second,
$\|\sqrt{p_i}-1\|_2^2\le\chi^2(p_i)$ and likewise for $j$,
so twice one minus the affinity is at most $4B(R)$.
Multiply by half the squared input difference and average the
two independent radial-posterior samples. The gain from revealing
directions is at most $4B(R)\operatorname{Var}(f\mid R)$.
Bound that variance by $E[f^2\mid R]$ and use the uniform
conditional estimate on $B(R)$. This proves (1).

## 2. Proof of the radial bound

Use as reference $Q$ the product of the **actual single-edge
radial marginals**. Let $L_d$ be the product likelihood relative
to $Q$ at a fixed vector $d$, and $p=E L_d$ the mixture density.
The cancellation we need occurs in the following single-edge
overlaps. Relative to central four-dimensional Gaussian radius
measure $\nu$, the likelihood is
$$
 l_d(r)=e^{-td/2}\sum_{k\ge0}
            \frac{(td r^2/4)^k}{k!(k+1)!}
        =1+td\,A+t^2d^2 B+O(t^3),
$$
where $A=r^2/8-1/2$ and $B=r^4/192-r^2/16+1/8$.
Here $d$ is a scalar at one edge. The series follows by
averaging a Gaussian shift over the direction. Its first three
$t$ derivatives on a fixed small interval are bounded by a
polynomial in $r$ times $C e^{Cr}$ uniformly in $d\in[0,4]$,
by differentiating the series. The marginal $\bar l=E l_d$
is at least $e^{-2t}$. All Taylor errors used below are
therefore uniform after integration, by Gaussian tails.
The central moments give
$E_\nu A^2=1/8$, $E_\nu A B=0$, $E_\nu A^3=1/16$.

At one edge set $b_i=l_{d_i}/\bar l-1$ for two or three
latent copies, and $D_i=d_i-m$. Each $b_i$ integrates to zero
under $\bar l\nu$. Thus
$$
 \begin{aligned}
 E_{\bar l\nu} b_i b_j
   &=(t^2/8-mt^3/16)D_iD_j+O(t^4),\\
 E_{\bar l\nu} b_1 b_2 b_3
   &=t^3 D_1D_2D_3/16+O(t^4).
 \end{aligned}                                               \tag{4}
$$
In particular the degree-three terms involving $d_i^2-E d^2$
drop out by orthogonality. An $O(Vt^3)$ remainder would not
suffice at the target scale.

For two or three independent draws of the latent field, with
at most one of them instead fixed arbitrarily, we have
$$
 E\int\prod_i L_{d_i}\,dQ\le 1+\delta.                         \tag{5}
$$
To verify this, multiply the single-edge expectations of
$\prod_i(1+b_i)$, use $1+z\le e^z$, and sum (4) over edges.
Integrate one random copy at a time. Conditional on the others
the exponent involving that copy is linear in its $D_e$, with
coefficients at most $10t^2$ in absolute value for small $t$,
by $|D_i|\le4$. Use (2) and bound the extra exponent uniformly
by $CK Vt^4$. After removal of the random copies no monomial
remains, since each involves two or three distinct copies. This
proves (5) including the uniform case with one fixed copy.

For one fixed copy and one random copy we also have
$\int L_d p\,dQ\ge e^{-CVt^4}\ge1-\delta$. Indeed take logs
of the single-edge pair factors before averaging the random
copy. Their logarithms agree with the centered pair term in
(4) up to $O(t^4)$ uniformly. Its expectation vanishes, so
Jensen gives the lower bound. Consequently
$$
 \sup_d \int L_d(p-1)^2\,dQ\le 3\delta.                       \tag{6}
$$

Write $g=E[f L_d]$ as a function of the readings. The desired
squared norm is $\int g^2/p\,dQ$. On $p\ge1/2$ it is bounded
by $2\int g^2dQ$. If $d,d'$ are independent latent draws,
$J(d,d')=\int L_d L_{d'}\,dQ$ need not have a small second
moment just from its first moment. To bound it, square the
single-edge pair factors inside their product, doubling the
pair coefficient in (4) with a uniform $O(t^4)$ error. The
same proof of (5), enlarging $C$ in $\delta$, gives
$E J^2\le1+\delta$. Since $E J=\int p^2 dQ\ge1$, it follows
that $E(J-1)^2\le\delta$. Hence
$$
 \int g^2dQ= E[f f'(J-1)]\le\sqrt\delta
$$
by centering, independence and Cauchy–Schwarz. On $p<1/2$ use
$g^2/p\le E[f^2 L_d]$ pointwise and (6), for a contribution
at most $12\delta$. This proves (3).

## 3. What remains

The angular argument uses no spatial mixing. The scalar step
asks for sub-Gaussian control of small signed perturbations of
one slice of temporal plaquettes. For instance, a sufficient
condition for (2) is an operator bound $2K$ on their $d$-vector
covariance throughout those small tilts, by integrating the
log moment generating function twice. This needs no control of
a susceptibility of raw gauge frames. Conversely, (2) has not
been deduced here from the Wilson action, and it would address
only the first condition in [flow.md (7)](flow.md#6-a-scale-by-scale-diagnostic).

## 4. Two checks on the power of $t$

These are invariant laws, without Wilson dynamics.

* Pick $M$ vertex-disjoint elementary squares, draw one common
  fair sign $F$, and set each oriented holonomy in $X$ to $F I$,
  with $Y=X$. Fill remaining links arbitrarily and apply uniform
  vertex gauges. All $d_e=4$, so radii carry no sign information.
  The noisy quaternion loop product has scalar part with mean
  $16t^2 F$ conditional on the frames and sign, by independence
  and the four means $2\sqrt t X_e$ (conjugate for reverse
  edges). Its second moment is at most $(4+4t)^4$ by the
  product of squared norms. The disjoint-square average has
  conditional variance at most $(4+4t)^4/M$. Its squared
  correlation with the sign is at least
  $256Mt^4/((4+4t)^4+256Mt^4)$. Such packings can have $M$
  proportional to $V$. Thus the order $Vt^4$ in (1) is sharp
  over invariant laws at small $Vt^4$.
* With the same first-slice encoding take $Y=FX$. Then
  $d_e=2+2F$ everywhere. The average of the squared radii over
  $m$ edges has conditional mean $4+2t+2tF$ and variance at
  most $(8+16t)/m$ by the noncentral chi-square formula.
  Its squared correlation with $F$ tends to one if $mt^2$
  tends to infinity. This is compatible with $Vt^4\to0$ when
  $m$ is proportional to $V$. This law violates the required
  concentration scale in (2).

[check_early.py](check_early.py) checks the single-edge moments
with rational arithmetic, counts the surviving edge sets on a
unit cube and exercises the two signal scales.
