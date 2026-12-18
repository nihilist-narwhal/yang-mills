# E52. A discrete rotor comparison for the parallel step

[E50](E50-helicity.md) · [Strip tests and obstruction](E53-strips.md) · [Arithmetic certificate](check_rotor.py)

This answers the convex-inverse question in Neon's follow-up and
extends it to discrete spins. The comparison is unconditional
mathematics. Its application to the full O(3) transfer needs control
of the actual sector traces. Here $Y$ is the unnormalized angular
charge variance, with E50's normalization applied only at the end.

## 1. Continuous lemma

Let $\psi$ be nonzero, nonnegative, convex and nondecreasing on the
positive half-line with $\psi(0)=0$. Assume the displayed integrals
are finite. Then
$$
 \frac{\int_0^\infty\psi(u)^2 e^{-u}du}{\int_0^\infty\psi(u)e^{-u}du}
 \ \ge\
 \frac{\int_0^\infty[2\psi(u/2)]^2e^{-u}du}
      {\int_0^\infty 2\psi(u/2)e^{-u}du}.
$$
Use the increasing inverse $\phi$ on $x>0$, allowing an initial flat
segment of $\psi$. Layer cake gives the two ratios as twice the
means of the probability densities proportional to
$e^{-\phi(x)}$ and $e^{-2\phi(x/2)}$, respectively. Their likelihood
ratio is increasing since $2\phi(x/2)-\phi(x)$ is nondecreasing
by concavity (differentiate almost everywhere on compact interior
intervals). An increasing likelihood ratio orders the means by
the covariance inequality. This includes equality on shifted rays.
In the original notation the result is $E_1 x\ge 2E_2 x$.
There is no positive universal additive constant in this continuum
version.

## 2. Matching the first mean on a discrete spectrum

Fix increasing distinct $x_i$ and positive multiplicities $d_i$.
Write $M(f)=\sum d_i x_i e^{-f_i}/\sum d_i e^{-f_i}$.
If $f$ is **nondecreasing and concave** on these nodes and the
linear profile $a x$ matches $M(f)$, then
$$
                     M(2f)\le M(2a x).                         \tag{1}
$$
The multiplicities are included just once at either temperature.

**Proof.** First work on a finite support with at least two nodes.
Set $F_s=sf+b_s x$ for $0\le s\le1$, with $b_s$ chosen so
$M(F_s)=M(f)$. The mean is strictly decreasing in $b_s$
(derivative minus the variance). Since $f$ is nondecreasing,
$b_s\ge0$, $b_0=a$, $b_1=0$. For $t=1,2$ let $P_t$ have weights
$d_i e^{-t F_s(i)}$, and put
$R_t=\operatorname{Cov}_t(x,f)/\operatorname{Var}_t(x)$.
Implicit differentiation gives $b_s'=-R_1$ and
$$
 \frac{d}{ds}M(2F_s)=2\operatorname{Var}_2(x)(R_1-R_2).
$$
Here is the useful change of measure. On pairs $i<j$ give mass
proportional to
$$
              P_t(i)P_t(j)(x_j-x_i)^2.
$$
Then $R_t$ is the mean secant slope $(f_j-f_i)/(x_j-x_i)$,
decreasing in **both** endpoints. The pair law is positively
associated. Indeed its support is a sublattice and its mass is
log-supermodular by the nonnegative mixed derivative of
$2\log(y-x)$ on $x<y$. Equivalently, the conditional distribution
of $j$ shifts upward with $i$ since
$[(x_j-x_{i'})/(x_j-x_i)]^2$ increases with $j$ for $i'>i$,
taking zero below the new support. Conditional covariance and
then covariance of the conditional means prove association.
Passing from $t=1$ to $2$ reweights by
$e^{-F_s(i)-F_s(j)}$, also decreasing in both endpoints.
Thus $R_2\ge R_1$. Integrate to prove (1).

For $x_\ell=\ell(\ell+1)$, $d_\ell=2\ell+1$, the infinite result
follows by truncation when the partition sums and first moments
are finite. The matching linear slopes converge by bracketing
the unique positive slope with two nearby slopes and using
convergence of the three means. The doubled linear means converge
the same way. A growing cutoff is necessary when using the
infinite rotor constant below.

## 3. A certified rotor margin

Write $m(t)=M(t x)$ for the infinite spin rotor. Then
$$
 m(t)\ge 9/20 \quad\Longrightarrow\quad
             m(t)-2m(2t)>1/3.                                \tag{2}
$$
This yields the requested $1/9$ after dividing by three.
The threshold is sufficient. At arbitrarily small stiffness
a uniform positive margin would be impossible.

Here are details of the [standard-library certificate](check_rotor.py).
For $0<t\le1/25$, put $h=\sqrt t$ and use half-line midpoint
sums $h\sum_{j\ge0}f((j+1/2)h)$ of $2u e^{-u^2}$ and
$2u^3 e^{-u^2}$, denoted $F,G$. Then $G/F=t(m(t)+1/4)$.
Midpoint Euler–Maclaurin through order eight gives, for $s\le2/25$,
$$
 F(s)=1+s/12+7s^2/480+31s^3/8064+O_*(s^4),
$$
with the coefficients for $G$ multiplied by $1-k$ in degree $k$.
For either function the absolute fourth-order coefficient plus
remainder is bounded in units of $s^4$ by
$(|f^{(7)}(0)|+\int|f^{(8)}|)/(30\cdot8!)$ since
$\sup|B_8|=1/30$ on the unit interval. Differentiating the Gaussian
polynomial and integrating monomials in absolute value gives the
rational bound in the script. It checks $F\ge1$ and
$$
 |G/F-(1-s/12-s^2/45)|\le(7/50)s^3.
$$
Consequently $m(t)-2m(2t)\ge 1/3+t/15-9(7/50)t^2>1/3$.

For $t\ge1/25$ put $q=e^{-2t}\le.925$. The mean is increasing in
$q$, and below $9/20$ at $.09$. The script bisects $[.09,.925]$
until on each interval the mean at its low endpoint minus twice
the mean at the **squared** high endpoint exceeds $1/3$.
It uses outward integer rounding at scale $10^{27}$ and sums
through spin 48. For both sums the tail is below $10^{-27}$
by twice the first omitted term, checked at $.925$ using the
successive term ratio. All 6,636 terminal intervals pass.

## 4. Keeping the excited bands

In a width-$W$ transfer write $z_\ell=\sum_n\lambda_{\ell n}^H$,
$z'_\ell=\sum_n\lambda_{\ell n}^{2H}$ per magnetic substate.
Use $h=-\log z$, $c=-\tfrac12\log z'$ up to additive constants.
Then $Y_H=M(h)/3$ and $Y_{2H}=M(2c)/3$ by the magnetic quantum
number sum. The purity is $p_\ell=z'_\ell/z_\ell^2$.
E50's parallel term at $W=2H$ is $B=(Y_H-2Y_{2H})/2$.

**Sufficient test.** Find a nondecreasing concave profile $f$
with finite sums and
$$
                   M(h)\ge M(f),\qquad M(2c)\le M(2f).         \tag{3}
$$
Then $Y_H\ge .15$ implies $Y_H-2Y_{2H}>1/9$ and $B>1/18$.
Indeed by (1), $M(2c)$ is bounded by the doubled rotor mean at
the matching mean $M(f)$. The doubled rotor mean increases with
the matched first mean, so we may use $M(h)$ instead and apply
(2). This works even if the reference stiffness is below $.15$.

One sufficient choice is $f=h$ if $h$ is increasing concave and
$p_\ell$ nonincreasing. More flexibly let $u_i,v_i$ be successive
slopes of $h,c$ against $x$. A nonnegative decreasing sequence
$s_i$ with $u_i\le s_i\le v_i$ gives a reference by summing those
slopes. The two likelihood ratios then order the means in (3).
The smallest candidate is $s_i=\sup_{j\ge i}\max(0,u_j)$.
Check integrability of the reference if needed. On a finite
prefix this only tests that prefix.

**A quantitative version that allows bad sectors.** For positive
reference probabilities $P$ and ratios $r_i$ reweighting them,
$$
 M_{\rm new}-M_P=
 \frac{\sum_i(r_{i+1}-r_i)K_i(P)}{E_P r},
 \qquad K_i(P)=\sum_{j\le i<k}P_jP_k(x_k-x_j).
$$
This follows by expanding the covariance in pairs and telescoping.
Use finite truncations or absolute convergence. At time $H$ use
$P\propto d e^{-f}$ and $r=e^{f-h}$. At $2H$ use
$P\propto d e^{-2f}$ and $r=e^{2(f-c)}$. Let $\epsilon_1$ bound
the magnitude of the negative terms at $H$ after normalization
and $\epsilon_2$ the positive terms at $2H$. If $Y_H\ge .15$,
$$
                 B>1/18-(\epsilon_1+2\epsilon_2)/6 .          \tag{4}
$$
To see this, apply (1)–(2) at the larger of $M(h)$ and $M(f)$,
which exceeds $M(h)$ by at most $\epsilon_1$. The weights
$K_i$ can suppress errors in the tail. **This is a conditional
reduction.** Neither ground-state concavity alone nor a comparison
of $p_0$ with all other purities controls the two errors.
The widening term in E50 must still be paid for.
