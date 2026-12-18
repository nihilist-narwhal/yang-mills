# E59. Compare a wide box to one rescaled charge

[Charge law](E55-columns.md) · [Parity](E57-parity.md) · [Residual](E58-residual.md) · [Checks](check_aligned.py)

**Motivation.** The two independent replicas choose two independent
spin directions at low temperature. A single wide box chooses one.
Discarding the favorable tail differences between these distributions
therefore costs order $\beta$ even though the actual stiffness gain
is bounded at fixed size. There is a way to keep the common
direction in the comparison. It gives a sufficient positive-tail
bound that clears $1/18$ in every fixed-size cold limit. There is
no size-uniform rate here.

## 1. Exact replacement at the level of the second moment

Write $D$ for the horizontal magnetic charge on the periodic
$L\times 2L$ rectangle. Let $M$ be the analogous square charge.
One can use either of the following laws for $M$.

* The periodic square, to bound $B_1$ directly.
* A mixture of the periodic and antipodal squares with probabilities
  $1/(1+r^2),r^2/(1+r^2)$ from E57, to bound $S_2$.

Given the selected sign, let $M'$ be an independent copy. The
matched reference uses $M+M'$. Both conditional means are zero.
Thus **$\sqrt2 M$ has exactly the same second moment** and avoids
the second independent axis. The replacement does not preserve
the partition function away from zero twist.

Fix $h>0$ and write $T(X,x)=\Pr(X/\sqrt\beta+hG>x)$ for a
standard normal $G$ independent of the charge. Define
$$
 C_h(D,R)=2\beta\int_0^\infty x[T(D,x)-T(R,x)]_+\,dx .
$$
By symmetry and equal added variance, omitting the positive part
gives $(E D^2-E R^2)/2$. Consequently
$$
 B_1\ \text{or}\ S_2\ \le C_h(D,\sqrt2 M).                      \tag{1}
$$
In particular one can bypass the sign of E57's parity term by
taking the first option. Adding noise prevents discrete lattice
spacing from dominating a one-sided comparison. Fix $h=1/2$
in the tests below. Taking arbitrarily large noise risks merely
rephrasing the original second-moment question.

## 2. The cost of using the wrong number of axes

For **each fixed** $L\ge2$ and fixed $h>0$,
$$
 \liminf_{\beta\to\infty} C_h(D,M+M')/\beta>0,\qquad
 \lim_{\beta\to\infty} C_h(D,\sqrt2 M)<.054<1/18.             \tag{2}
$$
This holds for either square law. The antipodal weight is
exponentially small by E57 and its second moment is at most
$2\beta/3$ by the diamagnetic term, so it does not affect either
limit.

Put $u$ uniform on $[-1,1]$, $v=1-u^2$. These describe the
projection of the ground-state direction on the twist axis.
In the cold limit before the extra noise, the three scaled charges
$D,\sqrt2 M,M+M'$ (each divided by $\sqrt\beta$) tend to centered
normal mixtures with respective variances $2v,2v,v+v'$ where
$v'$ is independent of $v$. This follows also from the leading
term in section 3. Adding $hG$ preserves the difference. The
first and third laws have the same variance but different fourth
moments since $\operatorname{Var}(2v)>\operatorname{Var}(v+v')$.
Their continuous right tails must cross on the positive half-line.
Fatou's lemma on an interval with positive difference proves the
first assertion.

## 3. First correction for the aligned comparison

Use $d,S$ as in E50 (4) and
$g=V^{-1}\sum_{(j,k)\ne(0,0)}[4(x_j+y_k)]^{-1}$.
Let $\Delta$ mean wide minus square, and set
$$
 A(u)=(3u^2-1)\Delta g-\tfrac12(1+u^2)\Delta d-u^2\Delta S,
 \qquad b=h^2+2v .
$$
With $\phi_b$ the centered normal density of variance $b$, the
limit in the second part of (2) equals
$$
 2\int_0^\infty x\left[
 E_u\left\{-A(u)\phi_b'(x)+\frac{v}{12L^2}\phi_b'''(x)\right\}
 \right]_+\,dx.                                               \tag{3}
$$

Here are the expansion details. Spread angle
$\alpha=z k/\sqrt\beta$ over horizontal bonds, with $z=1$ on the
wide rectangle and $\sqrt2$ on the square. Then $z^2 V=2L^2$.
For the untwisted Gibbs law put
$Q=\sum n_i^\perp\cdot n_{i+1}^\perp$ and
$J=\sum(n_i\times n_{i+1})_3$ on horizontal bonds, with the
third coordinate the twist axis. The characteristic function
before noise is the expectation of
$$
 \exp\{\beta[(\cos(\alpha/L)-1)Q+\sin(\alpha/L)J]\}.
$$
Horizontal reflection replaces the current exponential by its
hyperbolic cosine. Conditional on the magnetization direction,
E50's tangent Gaussian expansion gives
$$
 E[\beta(Q-Vv)]/V\to -2gv+(1+u^2)(g-d/2),\qquad
 E[(\beta J)^2]/V\to u^2 S .
$$
Indeed the length correction uses two tangent components of
variance $g$, the trace of the transverse projection on their
plane is $1+u^2$, and each component has horizontal neighbor
covariance $g-d/2$. The linear term in $Q$ sums to zero because
the fluctuations have zero mean over the sites. The quadratic
current points along the magnetization. The magnetization
direction is uniform at every coupling.

The leading conditional function is $e^{-vk^2}$. The cosine
quartic gives $z^2 v k^4/(12L^2\beta)$ times this function.
Subtracting the two characteristic functions after adding noise
and multiplying by $\beta$ thus gives the limit
$$
 E_u e^{-bk^2/2}\left[-A(u) k^2-\frac{v k^4}{12L^2}\right],
$$
where the expectation includes the bracket. Fourier inversion
and one integration from $x$ to infinity yield (3). The signed
version gives $E A=-(2\Delta d+\Delta S)/3$ as in E50.

For clarity, the inversion passes through a weighted tail integral.
The scaled characteristic difference converges in $L^1(dk)$
together with its first four derivatives. To see this, restrict
first to $|k|\le\beta^{1/12}$. In the fixed E50 tube with
rescaled coordinates $\pi$, both $|\beta(Q-Vv)|$ and $|\beta J|$
are bounded by $C_L\|\pi\|^2$ by the linear cancellations.
After factoring out $e^{-vk^2}$, the cosine exponent correction
is bounded by $C_L(k^4+k^2\|\pi\|^2)/\beta$ and the current
argument by $C_L |k|\|\pi\|^2/\sqrt\beta$. Taylor expansion of
the exponential and even hyperbolic cosine, also differentiated
up to four times, is dominated after scaling by a polynomial in
$|k|,\|\pi\|$ times $e^{o(1)\|\pi\|^2}$ under the Gaussian
tube bound and the added Gaussian in $k$. The exterior costs
$e^{-c_L\beta+O_L(\beta^{7/12})}$ up to polynomial factors.
Beyond this interval the first four unnoised derivatives are
bounded by a polynomial in $\beta$ using the charge moments at
zero angle (differentiate the bounded-spin integrand). The noise
then controls the tail. Inverting gives convergence of the
scaled density difference with uniform weight $1+x^4$, enough
for (3) by integration and the Lipschitz positive part.

## 4. A size-independent bound on the limiting integral

Both $\Delta d$ and $\Delta S$ are nonpositive by E50.
Also $0\le\Delta g\le1/12+1/(24L^2)$. The horizontal zero
mode gives this upper endpoint by the cosecant square sum.
The other modes decrease by the Poisson kernel formula. Explicitly
for $s_j=\sin(\pi j/L)$ and $w_j=2L\operatorname{asinh}s_j$
their total decrease is at most
$$
 \frac1{2L}\sum_{j=1}^{L-1}\frac{e^{-w_j}}{s_j(1-e^{-w_j})}
 \le \frac12\sum_{m\ge1}\frac{e^{-3.5m}}{m(1-e^{-3.5m})}<.017
$$
by the chord estimates in E53.

Take positive parts inside the expectation and separate the
two terms in (3). The first costs $E[\max(A,0)]$.
For the second, the density $2x^2\phi_b(x)/b$ on $x>0$ makes
$x^2/b$ a $\chi^2_3$ variable $Z$. Its cost is at most
$E[v/(12L^2 b)] E[(3-Z)_+]\le1/(24L^2)$ since
$E[(3-Z)_+]=6 f_{\chi^2_3}(3)<1$. Thus for $L\ge4$ the sum
is bounded by
$$
 \frac{2}{3\sqrt3}\left(\frac1{12}+\frac1{24L^2}\right)
        +.018+\frac1{24L^2}<.054 ,
$$
using E53 (2) for the mean contribution of the last two terms
in $A$. At $L=3$ use $3/392$ in place of $.018$. At $L=2$,
$\Delta g=17/192,\ \Delta d=-1/48,\ \Delta S=0$ give
$A=(53u^2-15)/192$ and
$E[\max(A,0)]=1/72+(10/192)\sqrt{15/53}<.042$.
This proves (2).

## 5. Tests and scope

Run `OPENBLAS_NUM_THREADS=1 python3 -B -W error check_aligned.py`.
The cold column is quadrature of (3). The other columns estimate
the direct bound in (1) from E57 samples with $h=1/2$, including
its truncation and mixing limitations. The script also prints the
mixture option and checks the signed integrals against the raw
second moments. The positive part can introduce upward sampling
bias. Errors are delete-one errors across seeds.

| L | Cold limit | $\beta=1.5$ | $\beta=2$ | $\beta=3$ |
|---:|---:|---:|---:|---:|
|2|.03033|.0231 ± .0011|.0246 ± .0014|.0251 ± .0027|
|4|.01971|.0159 ± .0004|.0159 ± .0014|.0131 ± .0026|
|8|.01730|.0138 ± .0009|.0119 ± .0015|.0105 ± .0021|
|16|.01675|.0096 ± .0013|.0146 ± .0017| — |

At $L=16,\beta=2$ the first run gave $.0258\pm.0039$.
The table uses the longer repeat. There is no certified
finite-temperature bound in this table.

**Next test.** For the direct comparison the measured object is a
difference of two Gaussian-smoothed charge tails at the same
threshold. Prove cancellation before taking its positive part,
using a common orientation or common column rotations in E55.
A fixed-size cold estimate cannot control a growing correlation
length. A separate lower bound for the parallel loss is still
needed at the same scales.
