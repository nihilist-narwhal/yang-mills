# A persistent prediction is readable to order smaller than the squared mesh

[Fixed-pin obstruction](fixed-pin.md#5-a-falsifiable-consequence-of-a-zero-gap) ·
[Locality bound](patch.md) · [Checks](check_patch.py)

The same observable must persist across a window. This matters
because we may average away independent **measurement** noise
even when the gauge fields themselves are highly correlated.
Here is a sufficient test on additive functions of a noisy field.
It has no supremum over individual gauge configurations.

## 1. A finite-window inequality

Use one fixed pin $P$, $m$ steps, and the predictors $f_j$ of
fixed-pin.md. Shift the origin to the start of the window.
Normalize $E f_0^2=1$. Write
$$
 d_j=E|f_j-f_{j+1}|^2,\qquad D=\sum_{j<m}d_j=1-E f_m^2 .
$$
These are absolute losses in the starting normalization. The
predictions are nested projections when one includes the
remaining arc. In particular $E|f_j-f_0|^2\le D$.

On step $j$ form the lifted sum $S_j$ of the adjacent spatial
link fields in a common frame, as in [observation.md](observation.md).
On actual links, transport the second slice back by its temporal
links. We may additionally apply independent simultaneous
vertex gauges per interface. At unscaled precision $t$ observe
$$
 O_{j,t}=\sqrt t\, S_j+N_j
$$
with independent standard Gaussian noises. Let $\mathcal U$
include the entire lattice configuration and any extra frames,
but none of the noises. Fix the single-interface terminal
regressions
$$
 h_j=E[f_j\mid P,O_{j,\beta}],\quad
 H_j=E[h_j\mid\mathcal U],\quad
 H=m^{-1}\sum_{j<m} H_j .
$$
Each $H_j$ depends only on $P,S_j$ and is invariant under
simultaneous vertex transformations of its interface. Each has
zero mean given $P$. Exact conditional separation at $\beta$
implies $E|h_j-f_j|^2\le d_j$. Orthogonal projection yields
$$
 E|H_j-f_j|^2+E|h_j-H_j|^2\le d_j .
$$
Consequently
$$
 \|H-f_0\|_2\le\sqrt D+\sqrt{D/m},\qquad
 E\operatorname{Var}(H\mid P,(O_{j,\beta})_{j<m})
                    \le D/m^2 .                              \tag{1}
$$
For the first bound use the triangle inequality and Cauchy–Schwarz.
For the second, estimate $H$ by the mean of the $h_j$. The
errors $h_j-H_j$ are independent and centered **given**
$\mathcal U$. The errors $H_j-f_j$ need not be independent and
are kept out of this sum. The distinction is essential.

There is also a differential statement. Let $\nabla_j$ denote
the ambient gradient with respect to the input $S_j$ of the
$j$th summand, with the pin fixed. Gaussian differentiation and
Bessel's inequality for the orthonormal noise coordinates give
$$
 E\sum_j|\nabla_j H|^2\le\beta D/m^2.                           \tag{2}
$$
Indeed $\nabla H_j=\sqrt\beta E[(h_j-H_j)N_j\mid\mathcal U]$.
At a fixed cutoff the word is bounded. The estimate does not
differentiate the law of the input.

**On actual Wilson links.** With the ordinary unit-quaternion
metric the differential of $(U_e)\mapsto(S_j)$ has squared
operator norm at most 24. Each output link is a sum of a link
and a three-link product, with four isometric partial
derivatives. Each spatial input appears at most twice and
each temporal input at most six times. Cauchy–Schwarz and
counting occurrences prove the bound. Thus the sum of squared
group gradients of $H$ on the window, excluding the pin, has
expectation at most $24\beta D/m^2$.

## 2. What would rule out persistence?

Take $m=\lceil B/a\rceil$ with fixed physical $B>0$. A zero gap,
under [the fixed-pin hypotheses](fixed-pin.md#1-setup-and-hypotheses),
forces windows with $D$ as small as desired. In (1) the target
$H$ retains order-one variance but can be read with error
at most $D a^2/B^2$ in mean square. Its variation under
independent local link noise, measured by (2), is also small.

For example, either of these **open** bounds, with a common
finite $K$ in the physical limits, would rule out those windows:
$$
 \begin{aligned}
 E H^2 &\le K a^{-2}\, E\operatorname{Var}
            (H\mid P,(O_{j,\beta})_{j<m}),\\
 E H^2 &\le \frac{K}{\beta a^2}\,
                  E\sum_{e\text{ in window}}|\nabla_{U_e}H|^2 .
 \end{aligned}                                                \tag{3}
$$
It is enough to test these particular regressions, on the
normalized windows of interest. An additive error tending to
zero in the physical limits is harmless. The second test is a
restricted Poincaré inequality on a spacetime slab. The pin is
held fixed when differentiating and averaged in the estimates.
No gap of the full stochastic dynamics, across all sectors
or rare pin values, is required.

Unlike an arbitrary low-energy variational vector, $H$ is
close to a fixed-pin prediction. The [patch bound](patch.md#5-application-to-predictions-with-a-pin)
therefore restricts the information available locally. On any
chosen fixed horizon, the norm of the projection of $H$ onto
a permitted patch set with the pin is at most
$\sqrt D+\sqrt{D/m}+o(1)$ for patches on the starting slice,
with the starting normalization. A broad coherent mode could
still satisfy this restriction.

## 3. A sharp control

Use a stationary Gaussian chain with $r=e^{-a\omega}$, variance
$v=r/[\beta(1-r^2)]$, and $f_j=r^j X_j/\sqrt v$.
For $O_j=X_j+X_{j+1}+N_j/\sqrt\beta$ the output is
$h_j=r^{j+1}O_j/[(1+r)\sqrt v]$. In particular
$$
 D=1-r^{2m},\qquad
 E\left|m^{-1}\sum_j h_j-H\right|^2
       =\frac{r}{(1+r)^2}\frac{D}{m^2}.                       \tag{4}
$$
This is the error of the displayed estimator, an upper bound
on the optimal error. For fixed $B,\omega>0$ the optimal error
also has order $a^2$. In units of $X/\sqrt v$, the matrix of
pair sums is $A$, the noise variance is $s=(1-r^2)/r$, and
the prior covariance is $\Gamma_{ij}=r^{|i-j|}$. The posterior
precision is $\Gamma^{-1}+A^*A/s$. Its norm is at most
$(1+r)/(1-r)+4/s=O(1/a)$ by the tridiagonal inverse and
$\|A\|\le2$. The target coefficient vector has squared norm
of order $1/m$ since it equals $A^*w$ for the positive weights
$w_j=r^{j+1}/[(1+r)m]$. This gives the matching lower bound.

The coefficient of $a^2$ in (4) tends to zero with $\omega$,
while the target variance approaches one. A weaker power or a
constant depending on the soft mode would miss the obstruction.
This control also illustrates why locality alone is insufficient.
It is a scalar test, without the Wilson early information bound.

## 4. A direct experiment on the original SU(2) links

There is a second channel where both ends admit estimates from
the Wilson law itself. Keep the **raw spatial links** at the pin
as known data $P_{\rm raw}$. Observe every other link $U_e$
by independent four-dimensional Brownian drifts
$$
                  Z_e(t)=t U_e+B_e(t).
$$
This observation uses no lifted sums. The target is still $H$
from §1. Its mean conditional on the raw pin is zero by gauge
invariance and centering at the pin orbit. Write
$R(t)=E\operatorname{Var}(H\mid P_{\rm raw},Z(t))$.
Use a fixed physical period $R_{\rm box}$, and assume
$\beta\asymp\log(1/a)$ with fixed comparison constants.

**Low precision.** At $t_0=a^{1+\epsilon}$, any fixed
$\epsilon>0$, we have $R(t_0)\ge(1-o(1))E H^2$.
This estimate is uniform in square-integrable gauge-invariant
inputs centered at the pin. Condition on the raw pin and
average independent vertex gauges at every vertex off that
slice. All unknown links have unit norm, so the radii of
$Z_e(t)/\sqrt t$ have a fixed product law independent of the
entire underlying configuration. No electric scalar estimate
is needed.

Apply [the angular proof](early.md#1-proof-of-the-angular-bound)
to the four-dimensional graph with pin edges removed and
pin vertices fixed. For clarity, at given radii $r_e$ the
directional density per link for a fixed frame is proportional
to $\exp(\sqrt t\,r_e\, u\cdot U_e)$. The inner product of two
such densities is $1+k_e$ with
$|k_e|\le C t r_e^2\exp(C\sqrt t\,r_e)$. Averaging over two
independent gauge choices kills every edge set with a degree-one
vertex off the pin. Unrooted surviving components have at
least four edges. A component meeting the pin has at least
three, since different pin vertices cannot be joined through
the exterior in fewer steps on a sufficiently large torus.
Connected sets of size $l$ cost at most $C^l$ choices per
root and each absolute factor costs $O(t)$ on integration
over its independent radius. The expected uniform upper
bound on the conditional angular chi-square divergence is thus
$$
 \delta_t=\exp\{C(V_4 t^4+V_3 t^3)\}-1 ,
$$
where $V_4=O_{R_{\rm box}}(a^{-4})$ and $V_3=O_{R_{\rm box}}(a^{-3})$
count bulk and pin vertices. At fixed radii, pairwise Hellinger
affinity squared is at least one minus four times the uniform
chi-square bound. For likelihoods $p_i,p_j$ and their mixture
$\bar p$, Cauchy–Schwarz gives $\int p_i p_j/\bar p\ge
(\int\sqrt{p_i p_j})^2$. Apply this to the two-sample formula
for residual variance and integrate radii. Therefore
$R(t)\ge(1-4\delta_t)E H^2$. This also covers the larger
$t_0=a/\log(1/a)$ at each fixed period.

**High precision.** For a sufficiently large constant $C_*$ and
$T=C_*\beta$, the same direct channel satisfies
$$
 R(T)\le \frac{C}{T}E\sum_{e\notin P_{\rm raw}}|\nabla_e H|^2
                     +o(a^2)E H^2
       \le C' D/m^2+o(a^2)E H^2 .                              \tag{5}
$$
Constants in the first term are independent of the period.
Here is a proof that allows an exceptional observation set.

* A single quaternion on $S^3$ in an external field of length
  $h\gg1$ has Poincaré constant at most $C/h$. In polar angle
  $\theta$ the radial density is $p\propto\sin^2\theta\,e^{h\cos\theta}$.
  For $\theta\le A/\sqrt h$ with fixed large $A$, the left
  cumulative mass is at most $C p(\theta)/\sqrt h$ by direct
  comparison with $\theta^2$ there. Beyond that cap
  $(\log p)'=2\cot\theta-h\sin\theta\le-c\sqrt h$.
  Below $\pi/2$ use $\sin\theta\ge 2\theta/\pi$, and above it
  use the sum of $h\sin\theta$ and $2|\cot\theta|$.
  Thus the right tail there is at most $C p(\theta)/\sqrt h$.
  The one-dimensional Cheeger inequality gives radial
  Poincaré constant $C/h$. The cap has probability bounded
  below by the same estimates. For each angular direction
  replace the function by its radial average in this cap.
  The squared error is bounded by the radial variance times
  a constant. Apply the ordinary sphere inequality on $S^2$
  to the resulting angular function, using Jensen and
  $\sin^2\theta\le A^2/h$ inside the cap. This proves the
  full single-site assertion with the round metric.
* For fixed readings, the posterior is the Wilson law with
  linear link fields $Z_e(T)$. On the event
  $\min_e |Z_e(T)|\ge T/2$, each conditional single-link law
  has net field at least $T/2-6\beta$, since the fundamental
  plaquettes are linear in each quaternion. To combine sites,
  let $L_e$ be the reversible single-site Laplacian plus the
  gradient of the log density as drift, and $L=\sum_e L_e$.
  The preceding gap bounds $\sum_e E(L_e u)^2$ below by
  $c T E|\nabla u|^2$ in this posterior for $T\gg\beta$.
  By integration by parts the cross terms for $e\ne f$ are
  $$
  E[L_e u\,L_f u]=E|\nabla_e\nabla_f u|^2+
    E[(\nabla_e\nabla_f V)(\nabla_e u,\nabla_f u)]
  $$
  with $V$ the posterior negative log density. The mixed
  Hessian has row sums of block norms at most $18\beta$,
  by the six plaquettes and three other links per plaquette.
  Hence $E(Lu)^2\ge(cT-18\beta)E|\nabla u|^2$. Applying this
  to the eigenfunctions on the connected compact product
  proves a posterior Poincaré bound $C/T$.
* The bad event has probability at most $C V_4 e^{-c T}$
  **given any latent field**, by the Gaussian tail and union
  bound. Choose $C_*$ once so this is $o(a^2)$ at every
  fixed period. On that event bound posterior variance by
  the posterior second moment and integrate. This explains
  the relative error in (5) without any sup norm of $H$.
  For the gradient term integrate the good-event bound and
  use §1. The sum over links excludes the pin edges.

**Remaining test.** The drift identity of [observation.md](observation.md)
now uses the raw unpinned link vector $U$. Set
$$
 c_H(t)=\frac{E\|\operatorname{Cov}(H,U\mid P_{\rm raw},Z(t))\|^2}
                    {R(t)} .
$$
For nonzero $H$ the exact integral from $t_0$ to $T$ is
$\log(R(t_0)/R(T))$. Combining both endpoint bounds shows
that a zero gap would force arbitrarily large **additive
excess** over $2\log(1/a)$ for the particular window targets
constructed above. Indeed take $D\le\eta$ arbitrarily small
at fixed $B$, so $E H^2\ge(1-2\sqrt\eta)^2$ for small $\eta$.
Then the excess is at least $\log(1/\eta)-O_B(1)$ in the
cutoff limit. A common upper bound on this excess would
exclude the obstruction. We have no such intermediate-precision
bound. The order of limits and the external hypotheses used
to produce the windows remain as in fixed-pin.md.

## 5. Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_patch.py`.
At $B=1$, $m=2048$, the scaled optimal Gaussian errors
$m^2 R$ in §3 are about .2161661, .0453173, .0049503 and
.0004995 for frequencies 1, .1, .01 and .001 respectively.
The script also checks the minimum rooted paths in §4 and
integrates two coordinate Rayleigh quotients for the strong
single-link field. At $h=1000$ the values of $h$ times
variance over gradient energy are .500500 for the axial
coordinate and .999498 transversely. The quadrature and
Gaussian calculations are numerical checks, with no claimed
enclosures or four-dimensional mass measurement.
