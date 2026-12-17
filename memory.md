# The sign of physical memory and a positive sum for the gap

[Map](proof-map.md) · [Moving Wilson background](response.md) · [Checks](check_memory.py)

**Finding.** The time-dependent background calculation has the
wrong separated-time sign to be used directly as either of two
physical scalar actions. This conclusion holds even after adding
arbitrary terms of fixed finite time range to that calculation.
It does not conflict with asymptotic freedom. A gauge-fixed
classical background and a measured physical variable have
different definitions.

The second comparison gives an equivalent gap test after
reconstruction. Every term in its sum is nonnegative. The hard
part is bounding arbitrarily delayed contributions in the
interacting theory.

## 1. Condition on the same reading along time

Let $T$ be a positive self-adjoint transfer operator, for example
the finite spatial Wilson transfer on gauge-invariant functions.
For an independently noisy reading of each slice use positive
likelihoods $f_y$ and put $M(y)=T^{1/2} f_y T^{1/2}$ with $f_y$
acting by multiplication. The record density on a circle is
proportional to $\operatorname{Tr}\prod_t M(y_t)$ by cyclicity.
Take bounded twice differentiable likelihoods locally in $y$
and suppose that at the constant record $y_*$ the compact
operator $M$ has a simple positive leading eigenvalue $\lambda$
with unit vector $u$. In infinite time, obtained by the leading
eigenprojection on a long complementary arc, the mixed derivative
of the negative log density at distinct sites is
$$
 \partial_{y_0}\partial_{y_n}(-\log p)
 =-\langle v,(M/\lambda)^{n-1}v\rangle\le0,\qquad n\ge1,
 \quad v=(1-uu^*)M'(y_*)u/\lambda .
$$
Insert the two derivatives in the product. Subtracting the
product of the first derivatives removes the top projection.
Positivity of $M$ gives the sign. The identity also works for
a differentiable positive transfer factor $M(y)$ describing
a sharper record under the same spectral hypotheses. There
is no assertion about general observations spanning adjacent
slices or records varying with time.

## 2. Invert the equilibrium covariance

Use a fixed physical time step $b>0$ in a reconstructed theory.
Let $v$ be a nonzero vector orthogonal to the vacuum, with no
spectral mass at zero energy. Its normalized correlations are
$$
 C_n=\langle v,e^{-b|n|H}v\rangle/\|v\|^2
     =\int_{[0,1)} r^{|n|} d\mu(r).
$$
Here $\mu$ is a probability. This includes a real centered
physical slice observable of a positive transfer chain. It
allows gapless spectra. Put $s=4\sin^2(\nu/2)$ and define
$$
 C(s)=\int \frac{1-r^2}{(1-r)^2+rs}\,d\mu(r),\qquad
 K(s)=1/C(s).
$$
The Fourier coefficients of $C$ are $C_n$ by integration of
the Poisson kernels, which all have unit mean. $K$ is the
inverse covariance symbol, or quadratic Legendre action Hessian
when the latter exists. It is continuous with $K(0)=0$ if
$C(0)=\infty$. It may differ from the record Hessian in §1.

**Sign.** Write $k_n$ for the Fourier coefficients of $K$.
Then $k_0>0$ and $J_n=-k_n\ge0$ for every $n\ge1$.
For finite atomic measures $C(s)$ is a nonnegative constant
plus a sum of positive multiples of $1/(s+a)$, $a>0$.
Between consecutive negative poles it decreases from positive
to negative infinity. There is one further zero left of all
poles when the constant is positive and there are poles.
These account for all zeros by degree. Thus $1/C$ is an affine
function of nonnegative slope plus terms $-c/(s+a')$ with
$c,a'>0$, since $C'$ is negative at each zero. This includes
the constant or affine cases by empty sums. The coefficient of
$s$ at lag one is $-1$, and the coefficients of each
$1/(s+a')$ are positive by a geometric series. This proves
the sign. Approximate an arbitrary $\mu$ by finite probabilities
on $[0,1)$. At each $s>0$ the integrands extend continuously
to $r=1$. The inverse symbols are uniformly bounded since
$C(4)=\int(1-r)/(1+r)\,d\mu>0$. Dominated convergence passes
the sign to each Fourier coefficient.

Poisson summation at radius tending to one (Abel convergence
for continuous functions) and monotonicity of the positive
series give
$$
       2\sum_{n\ge1}J_n=k_0-K(0)\le k_0.
$$
In particular the Fourier series of $K$ converges absolutely.

**Comparison.** In [response (2)](response.md), the coefficient
is strictly positive after the spatial sum for every $n\ge2$.
A finite-range correction leaves all sufficiently large lags
unchanged. Neither physical sign above permits this. The same
argument rules out an expansion with a finite-range leading
term, that positive tail as its first nonlocal term, and a
remainder of smaller order at each fixed separated lag.
Extra contributions at the same or earlier order could restore
the sign. This test does not exclude a change of variables
nonlocal in time or imply that a negative shift of a local
kinetic coefficient by itself is impossible.

## 3. Exact weighted test for the spectral edge

Define a symmetric nonnegative measure on integer jumps by
$f(0)=0$, $f(\pm n)=J_n/k_0$ for $n\ge1$. Its total mass is
at most one. Its missing mass is $K(0)/k_0$. Then
$$
 C_n=\frac1{k_0}\sum_{j=0}^\infty f^{*j}(n) .                 \tag{1}
$$
The zeroth power is the atom at zero. Indeed $K=k_0(1-\hat f)$.
First use $t f$ for $0<t<1$ to expand the reciprocal. On
$\hat f\ge0$ the inverse is bounded by $C(s)$, on
$\hat f<0$ by $1/k_0$. This is integrable even for a gapless
theory. Dominated convergence on the symbol side and monotone
convergence on the coefficient side give (1).

Consequently for $m>0$,
$$
 \boxed{\quad \sum_{n\in\mathbb Z} e^{mn} C_n<\infty
    \quad\Longleftrightarrow\quad
       \frac2{k_0}\sum_{n\ge1}J_n\cosh(m n)<1 .\quad}         \tag{2}
$$
Use Tonelli and sum the geometric series over the number of
jumps. The supremum of admissible $m$ including zero as a
fallback is $-\log\sup\operatorname{supp}\mu$ by the
spectral formula, with the natural infinity convention.
No assertion at the edge is needed.

On a total family of such vacuum-orthogonal vectors, one common
$m>0$ satisfying (2) implies a physical spectral lower bound
$m/b$ by orthogonality to the lower spectral subspace. A gap
$\Delta>0$ gives (2) for each $0<m<b\Delta$ on the whole
vacuum complement. Existence, nontriviality, the vacuum and
totality still have to be established for Yang–Mills. This
criterion requires no uniform margin on the family in the
reconstructed theory. Using it before taking limits would
require actual limit control.

## 4. A very small component can dominate the test

Use $C_n=0.999(0.4)^{|n|}+0.001(0.97)^{|n|}$. The exact
decay exponent is $-\log(0.97)=0.0304592\ldots$. The coefficients
start at $J_1=0.476829$, $J_2=0.0001703$, $J_3=0.0001651$.
Inverting the two-pole symbol gives one negative pole residue
and hence a geometric tail for $J_n$ after lag one.

| $m$ | Weighted sum on the right of (2) |
|---:|---:|
| 0.0200 | 0.70437 |
| $-\log(0.97)$ | 1 |
| 0.0306 | 1.15223 |

At the middle row even truncating at 10,000 lags gives only
0.99563. A partial sum at or above one can reject a proposed
strict test. A partial sum below one needs an upper bound on
the rest. [The script](check_memory.py) also checks the two
opposite time signs by independent finite differences.

**Next target.** In a positive Wilson slice model, eliminate
unobserved modes and bound the total weight of long jumps
relative to the missing mass. In fact (2) is precisely
$2\sum J_n(\cosh(mn)-1)<K(0)$. Tests confined to the first
few times or to the unnormalized kinetic coupling miss one
side of this comparison.
