# E26. From static holonomy cost to a bound on the interacting spectrum

[Static determinant](holonomy.md) · [One-site transfer](valley.md) · [Fixed torus](E25-periodic.md) · [Gap test](E21-pairing.md) · [Checks](check_periodic.py)

**Result and scope.** On a periodic spatial SU(2) Wilson cube of
side $L\ge2$, write $\lambda_*$ for the top physical transfer
eigenvalue, $\lambda_\chi$ for the largest in electric center sector
$\chi\in\widehat{(\mathbb Z/2)^3}$. There are absolute positive
constants $A,C,c$ such that
$$
 \boxed{\quad \beta\ge A L^{16}\quad\Longrightarrow\quad
 0\le -\log(\lambda_\chi/\lambda_*)\le
 C\exp[-c\sqrt{\beta/L^3}]\qquad\text{for each }\chi .\quad}       \tag{1}
$$
This is an **upper** bound on the full lattice gap from nearly
degenerate winding sectors. A neutral local experiment cannot excite
the charged states. The range of volumes is much smaller than the
ones expected at fixed physical size along asymptotic freedom.

The mechanism is a barrier for the equilibrium transfer eigenfunction.
At least one spatial holonomy must pass through a noncentral value to
change its sign continuously. In that band the quadratic comparison
loses a factor of order $1/L$ in log norm, including the transverse
fluctuations at zero spatial momentum. We bound the true compressed
operator there. Large jumps across the band have a separate estimate.

## 1. Work before gauge projection

Put $V=L^3$. On the full spatial link product use
$$
 T=M K M,\qquad M=e^{-\beta S_{\rm sp}/2},\qquad
 K(x,y)=b_\beta^{-3V}\exp(-\beta d(x,y)^2/2),
$$
where $d^2$ is the sum of squared Euclidean quaternion chords,
$S_{\rm sp}=\frac12\sum_p|P_p-1|^2$ on the slice and $b_\beta$
normalizes one kinetic factor relative to probability Haar.
Integrating temporal links projects to the gauge invariants.
The full operator commutes with gauge and seam flips. Its strictly
positive kernel gives a unique normalized positive ground vector $u$,
invariant under both groups. Thus the full top is $\lambda_*$.
The kernel is positive semidefinite by Gaussian restriction.

Here is a useful comparison with **relative** errors despite an
exponentially small ground eigenvalue. For $f\ge0$, $0\le t<1/2$,
$$
 \iint f(x)T(x,y)e^{t\beta d^2} f(y)
 \le (1-2t)^{-6V}\langle f,T f\rangle .                         \tag{2}
$$
Indeed the ambient Gaussian Fourier transforms in $\mathbb R^{12V}$
are ordered by this factor. Apply to the finite measure $Mf\,dx$
supported on the product of spheres. Subtract the common value at
zero and differentiate there to bound the same form with insertion
$\beta d^2$ by $12V\langle f,T f\rangle$.

Let $F$ be the average of half traces of all $L^2$ straight winding
lines in one chosen direction. It changes sign under its seam flip.
Write $B_F=\{|F|\le1/2\}$. We first prove
$$
 \|1_{B_F}T1_{B_F}\|\le (1-b/L)\lambda_*                       \tag{3}
$$
for some absolute $b>0$.

## 2. Gaussian comparison and the ground lower bound

Use $\delta=\beta^{-3/8}$, $\eta=\beta^{-1/4}$.
All constants below are independent of $L$ and $\beta$.
At a flat configuration $q$ let $D_q$ be linearized plaquette
curl in orthonormal link coordinates. Its operator norm is bounded
by incidence degree. For singular values $a_j$ including zeros put
$$
 h(q)=\tfrac12\sum_{j=1}^{9V}\omega(a_j),
 \qquad \omega(a)=2\operatorname{arsinh}(a/2),\qquad h_0=h(1).
$$
The comparison operator in scaled coordinates on $\mathbb R^{9V}$
has unit Gaussian convolution between multipliers
$\exp(-\|D_q X\|^2/4)$. Its norm is $e^{-h(q)}$ by singular
decomposition. In one variable the Gaussian
$\exp[-a\sqrt{1+a^2/4}\,X^2/2]$ has eigenvalue $e^{-\omega(a)/2}$
by integration and certifies the norm by the weighted Schur test.
At $a=0$ use convolution norm one. An affine offset inside the
squared norm can only lower this bound by translation and removal
of the perpendicular constant.

We have
$$
 \lambda_*\ \ge\ e^{-h_0}(1-C V\eta).                          \tag{4}
$$
Here are details controlling the zero directions. At identity use
exponential coordinates $X=\sqrt\beta\log x$ per link. Replace
$D_1^*D_1$ in the comparison by $D_1^*D_1+\eta^2 I$ and use its
normalized Gaussian ground state $\phi$. Its eigenvalue is at least
$e^{-h_0-CV\eta}$ by Lipschitz continuity of $\omega$. Restrict
$\phi$ to a fixed small chart per link, with square-root measure
change to Haar. Its trial norm is at most one.

Under the probability density proportional to
$\phi(X)T_{\rm Gauss}(X,Y)\phi(Y)$ both marginals are $\phi^2$.
Every coordinate variance is $O(1/\eta)$, and every coordinate of
$D_1 X$ has bounded variance by the singular basis. The probability
of leaving the chart is $O(V/(\beta\eta))$ by second moments.
In the chart the chord is bounded above by the Euclidean log
difference. The Haar Jacobian per link relative to flat scaled
measure with its constant removed is $(\sin r/r)^2$,
$r=|X_e|/\sqrt\beta$. The normalization
$b_\beta=(2\pi/\beta)^{3/2}(2\pi^2)^{-1}(1+O(1/\beta))$
follows by radial Gaussian expansion. Thus the loss from Jacobians
and constants in the expected log kernel is $O(V/(\beta\eta))$.

For each plaquette the remainder after the linear term in
$\sqrt\beta(P-1)$ is bounded by $C\beta^{-1/2}\sum_{e\in p}|X_e|^2$.
Its second moment on the chart is $O(1/(\beta\eta^2))$. The
expected absolute cross term with $D_1 X$ is $O(1/(\sqrt\beta\eta))$
by Cauchy–Schwarz. Both costs are $O(\eta)$ or smaller per plaquette.
Dropping the extra Gaussian mass helps the lower bound. Apply
$e^{-r}\ge1-r$ to the nonnegative error majorants inside the chart
and account for the omitted probability. This proves (4).

## 3. A uniform loss for flat fields in the band

Every flat field on the periodic cube is gauge equivalent to constant
commuting links by taking commuting roots of its three holonomies.
Write $\theta$ for the three adjoint rotation angles about their common
axis, taken modulo $2\pi$. With
$E(p)=\omega((4\sum_i\sin^2(p_i/2))^{1/2})$, Fourier decomposition gives
$$
 h(q)-h_0=2\sum_k [E((2\pi k+\theta)/L)-E(2\pi k/L)].
$$
Indeed the neutral color is unchanged, the two charged colors shift
by opposite angles, and curl has two transverse singular values per
color and momentum. This includes all zero modes by continuity.

If the absolute fundamental half trace in the chosen direction
is at most $3/4$, then $h(q)-h_0\ge b_0/L$ for an absolute $b_0>0$.
For clarity, all nonconstant Fourier coefficients of $E$ are
strictly negative. With $\lambda=4\sum_i\sin^2(p_i/2)$ the derivative
of $E$ in $\lambda$ is $1/\sqrt{\lambda(\lambda+4)}$, a Laplace
transform of a strictly positive density by multiplying the two
gamma integrals. Integrating from zero represents $E$ as a positive
mixture of $1-e^{-t\lambda}$, and the heat kernel coefficients are
strictly positive. By [the cusp calculation](holonomy.md#2-cancellation-over-the-spatial-momenta),
$\widehat E(n)=-1/(\pi^2|n|^4)+o(|n|^{-4})$. Keep only the
coefficients at $\pm L e_i$ in the absolutely convergent grid
difference. Since $1-\cos\theta_i=2(1-(\operatorname{Tr}H_i/2)^2)$
is bounded below, the estimate follows, including the finitely many
small $L$ by strict negativity.

## 4. Localize in link space and compare the nonlinear kernel

Use translated nonnegative smooth bumps $\psi_w$ supported within
geodesic distance $\delta$ per link of $w$, product over links,
normalized by $\int\psi_w(x)^2dw=1$. One scaled radial bump has
squared gradient integral $O(\delta^{-2})$ after normalization.
Comparing translates along a geodesic and multiplying overlaps
in $[0,1]$ gives
$$
 1-\int\psi_w(x)\psi_w(y)dw\le C d^2/\delta^2.
$$
By (2) the localization loss on nonnegative $f$ is at most
$CV/(\beta\delta^2)=CV\eta$ times its original quadratic form.
It suffices to bound each localized norm since
$\int\|\psi_w f\|^2dw=\|f\|^2$ and absolute values dominate.

Consider a chart meeting $B_F$. If at its center $w$ any plaquette
has $|P_p-1|>10\delta$, it remains at least $6\delta$ throughout.
The local norm is then at most $e^{-18\beta\delta^2}$ by the
kinetic contraction. This is negligible against (4) since
$h_0\le CV$ and $\beta\ge A L^{16}$.

Otherwise $w$ lies within $C L^2\delta$ **per link**, in a common
gauge, of a flat field $q$ satisfying the trace condition of §3.
Here is the quantitative argument.

* Gauge along paths from the origin in coordinate order in the
  cut-open box. Every transformed ordinary edge is within
  $C L^2\delta$ of one. Every wrapping edge in direction $j$ is
  within the same error of the straight rooted holonomy $H_j$.
  Indeed the paths compared have length $O(L)$, and sorting
  coordinate steps on the lifted grid costs $O(L^2)$ adjacent
  swaps, each changing the product by at most $10\delta$.
  The same argument gives $|[H_i,H_j]-1|\le C L^2\delta$ and
  compares each parallel winding trace to the rooted trace.
* $F$ changes by at most $L\delta$ from a band point to the
  center. Hence $|\operatorname{Tr}H_i/2|\le3/4$ in the chosen
  direction for large $A$. The imaginary part then has length
  bounded below. By the quaternion commutator formula, the
  other two holonomies can be moved by $O(L^2\delta)$ into
  its commuting circle by orthogonal projection and normalization.
  Use these commuting values on seams and identity elsewhere.

Use scaled left exponential coordinates at $w$. For each plaquette,
in ambient quaternions,
$$
 \sqrt\beta(P_p(x)-1)=b_p+(D_w X)_p+R_p,\qquad
 b_p=\sqrt\beta(P_p(w)-1),\qquad |R_p|\le C\sqrt\beta\delta^2 .
$$
Here $D_w$ is the actual derivative at $w$. Using it keeps the
Taylor remainder independent of the distance to the flat field.
The squared norm inequality gives
$$
 \beta S_{\rm sp}(x)\ge
 \tfrac{1-\eta}{2}\|b+D_w X\|^2-C V\beta\delta^4/\eta
 =\tfrac{1-\eta}{2}\|b+D_w X\|^2-C V\eta.                       \tag{5}
$$
Bounded incidence gives
$\|D_w-D_q\|_{\rm op}\le C L^2\delta$. This comparison is valid
after gauge changes since the same product of orthogonal maps acts
on the two derivatives.

On the chart, $\beta d^2\ge(1-C\delta^2)|X-Y|^2$ by the local
metric bound (or the imaginary part of the exponential). Haar
Jacobians are at most their flat values. Removing chart restrictions
in the positive Gaussian upper kernel, changing convolution variance
to one by dilation and dropping the perpendicular affine offset costs
at most $\exp(CV(\eta+\delta^2+1/\beta))$ in the prefactor, including
(5). The resulting derivative is
$\sqrt{(1-\eta)/(1-C\delta^2)}D_w$.
Singular values are Lipschitz in operator norm. Thus the local
log norm is at most
$$
 -h(q)+C V(\eta+L^2\delta)\le -h_0-b_0/L+C V(\eta+L^2\delta).
$$
Here $V\eta\le A^{-1/4}/L$ and $V L^2\delta\le A^{-3/8}/L$.
Combining with (4) and the relative localization loss proves (3)
by choosing the absolute $A$ sufficiently large.

## 5. The equilibrium vector has exponentially small mass in the middle

The lines in $F$ are disjoint so $|F(x)-F(y)|\le d(x,y)/\sqrt L$
by telescoping and Cauchy–Schwarz. Take
$$
 w(x)=\exp\{\nu(1/2-|F(x)|)_+\},\qquad
 \nu=\kappa\sqrt{\beta/V}
$$
for a small absolute $\kappa>0$. For every nonnegative $f$ the
form of $T$ with the additional factor
$\cosh(\log w(x)-\log w(y))-1$ is bounded by
$(C\kappa^2/L)\langle f,T f\rangle$. Indeed put $z=\beta d^2/V$.
The factor is at most $(C\kappa^2/L)e^{z/8}$ by
$\cosh r-1\le r^2 e^{|r|}$, and apply (2) with $t=1/(8V)$.

By the ground equation and symmetry,
$$
 \lambda_*\|wu\|^2-\langle wu,Twu\rangle
 =\iint wu(x)T(x,y)wu(y)\,[\cosh(\log w(x)-\log w(y))-1]
 \le (C\kappa^2/L)\lambda_*\|wu\|^2,
$$
where $wu(x)$ means $(wu)(x)$. On the other hand the left side
equals the form of $\lambda_*-T$ on $(w-1)u$, which is supported
in $B_F$. Apply (3), then choose $C\kappa^2<b/4$.
This gives $\|wu\|\le2$ and
$$
 \int_{|F|\le1/4}u^2\le4e^{-\nu/2}.                            \tag{6}
$$

## 6. Seven trial states and a consequence for purity

Under the stationary one-step pair law $u(x)T(x,y)u(y)/\lambda_*$
a sign change requires one endpoint in (6) or $d^2\ge L/4$.
The latter has probability at most $2^{6V}e^{-\beta L/16}$
by (2) with $t=1/4$. Both costs are bounded by the right scale
in (1). Multiplying $u$ by the product of the signs of the $F_i$
for any subset of directions gives a normalized gauge-invariant
trial vector in the corresponding character. The zero sets have
measure zero by analyticity. Its Rayleigh quotient divided by
$\lambda_*$ is one minus twice the probability that the product
changes sign. A union bound and the variational principle give (1).

Write $\varepsilon=C e^{-c\sqrt{\beta/L^3}}$. The largest weight
in the normalized time-$s$ spectrum bounds purity above. Therefore
$$
 B(s,L)\le (1+7 e^{-s\varepsilon})^{-1}.                        \tag{7}
$$
This excludes [E21](E21-pairing.md)'s $0.981$ target for $L=2s$
in the stated regime after increasing $A$. More generally at fixed
spatial $L$ any time reaching that target must be at least a constant
times $e^{c\sqrt{\beta/L^3}}$. E25 sees many more states at fixed
time. Equation (7) covers growing times and growing spatial sides.

**Where the estimate stops.** The comparison spends an extensive
error $O(L^3\beta^{-1/4}+L^5\beta^{-3/8})$ to detect a barrier
of size $1/L$. To follow the barrier further one needs control
of the **difference** between the two interacting free energies.
A volume-independent estimate on the separate norm densities would
still lose the small difference. The result gives no lower gap bound
and no continuum construction.
