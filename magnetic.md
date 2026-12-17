# Preserving the Wilson pair with the magnetic interaction on

[Common neighbor](coupling.md) · [Electric limit](midpoint.md) · [Proof map](proof-map.md)

**Scope.** Infinite Euclidean time, finite SU(2) spatial graphs with
free spatial boundary, one lattice step. The following examples admit
independent equilibrium endpoints with exactly the same pair law to a
common neighbor. Each statement is also valid for arbitrary disjoint
copies. All observations here are of gauge orbits.

| Spatial graph | Electric $\beta$ | Magnetic $\beta_s$ | Method |
|---|---:|---:|---|
| One square | 8 | 8 | Rational certificate, degree 12 |
| One square | 10 | 2/5 | Rational certificate, degree 14 |
| Two squares sharing one link | 8/5 | Any finite nonnegative value | Uniform character estimate |

A conditional independent redraw retains some signal in each case.
Indeed all electric multipliers are positive, and multiplication by the
magnetic weight is invertible here. Hence $P$ is injective and the
redraw covariance of any nonconstant centered real test with itself is
$\|Pf\|^2>0$. Coupling the redraw to the original input changes this
to exact independence for every test simultaneously.

## 1. Two adjacent squares, including relative orientation

The spatial graph consists of three paths of lengths $1,3,3$ between
two vertices. The electric kernel $H$ on orbits has an orthonormal
eigenbasis indexed by representation dimensions $a,i,j$ on the paths.
Indeed integration at bivalent vertices leaves the product holonomy
on each path. At either trivalent vertex SU(2) tensor multiplication
gives one unit invariant tensor exactly for
$a=|i-j|+1,|i-j|+3,\ldots,i+j-1$. By matrix-element orthogonality
each normalized basis function is $\sqrt{aij}$ times the contraction
of three unitary matrices between those unit tensors, hence bounded
by $\sqrt{aij}$. This keeps the full orbit, including the relative
color orientation of the two loops.

Write $k_i=I_i(\beta)/I_1(\beta)$. Electric convolution on each
link multiplies these basis functions, giving the uniform bound
$$
 |H-1|\le w=\sum_{a,i,j}aij\, k_a k_i^3 k_j^3-1<0.153
 \qquad(\beta=8/5).
$$
[Exact check](check_coupling.py) sums $i,j\le8$ with rational
Bessel enclosures as in §2. For the remaining terms use $k_a\le1$
and $\sum_a a=ij$ over allowed dimensions. Bound the tail of
$\sum_i i^2 k_i^3$ by a geometric series starting at 9 and use a
union bound on which path exceeds 8.

For any positive continuous magnetic half-weight $M$ the transfer
is proportional to $M H M$. If $\Omega$ is its positive ground
vector, write $\rho$ for probability proportional to $M\Omega$
times orbit Haar. Then $J=H\,\rho\otimes\rho/Z$, $Z=\int H\,d\rho^2$.
Its density $p$ relative to its **actual** marginals $\mu\otimes\mu$
satisfies
$$
 p(x,y)=\frac{Z H(x,y)}{(H\rho)(x)(H\rho)(y)}
 \ge [(1-w)/(1+w)]^2>0.54 .
$$
The desired triple density relative to $\mu^3$ is simply
$p(x,y)+p(x',y)-1$. Each marginal follows by integration.
This proof spends a global lower bound that deteriorates on large
graphs. Even independent copies have product densities with
exponentially small minima whenever the pair is nonconstant.

## 2. A continuous single square via a finite positive expansion

[Run the certificate](check_lift.py) with Python assertions enabled.
The optimization is a numerical search. The acceptance inequalities
use fractions, including the errors on all three pair marginals.

The half trace of the loop is $x=\cos\theta=2t-1$, with Haar
law $\nu(dt)$ equal to Beta$(3/2,3/2)$. Four central electric
increments give the orbit kernel
$$
 H(t,u)=\sum_{j\ge1} k_j^4 U_{j-1}(2t-1)U_{j-1}(2u-1).
$$
Here $U$ denotes the Chebyshev polynomial of the second kind.
Up to a constant the magnetic half-weight is $M(t)=e^{\beta_s t}$.
With $\Omega=Mg$, the eigenproblem is
$Lg=H(M^2 g)=\lambda g$, integrating against $\nu$.
Thus $J$ is proportional to $H(t,u)w(t)w(u)\,d\nu(t)d\nu(u)$
where $w=M^2g$.

Use degree $n$ Bernstein polynomials $B_i$ and a rational kernel
$H_0(t,u)=\sum C_{ij}B_i(t)B_j(u)$ from modes $j\le n+1$.
The code expands $U_k$ by taking the imaginary part of
$(\sqrt t+i\sqrt{1-t})^{2k+2}$, dividing by $2\sqrt{t(1-t)}$
and elevating degree with $(t+1-t)^{n-k}$. The positive Bessel
series is enclosed through index 80 with a geometric remainder
using the first omitted ratio. Rounding errors in $k_j^4$ cost
at most $j^2$ times their size. From the same series termwise,
$k_{j+1}/k_j\le\beta/(2(j+1))$, so the omitted uniform bound
starting at $j=n+2$ is at most
$$
 \frac{j^2 k_j^4}{1-((j+1)/j)^2(\beta/(2(j+1)))^4}.
$$
Write $e$ for the combined absolute error. Check $c=\min C>e$
and set $\xi=e/c$. For the degree 100 Taylor polynomial $E$
of $M^2$, the analogous geometric tail $\eta$ gives
$1\le M^2/E\le1+\eta$.

### Controlling the unknown vacuum

Compute $D_{ij}=\int B_iB_j E\,d\nu$ by rational beta moments.
Rounded power iteration supplies a positive vector $v$.
Set $g_0=\sum v_i B_i$ and $s_i=(CDv)_i/v_i$. Positivity gives
$$
 l=(1-\xi)\min s_i\le S=Lg_0/g_0\le
 u=(1+\xi)(1+\eta)\max s_i.
$$
Normalize $h=g/g_0$ to have maximum 1. Then
$h=(S/\lambda)Qh$ where each row of $Q$ is proportional to
$H(t,z)M^2(z)g_0(z)\,d\nu(z)$. At extrema $l\le\lambda\le u$.
Each row dominates $\delta=(c-e)/(\max C+e)$ times the same
probability proportional to $M^2g_0\,d\nu$. Consequently
$$
 \operatorname{osc} h\le(1-\delta)\operatorname{osc} h+u/l-1,
 \qquad 1-h\le d=(u/l-1)/\delta.
$$
For the first inequality use $\max Qh\le1$ and subtract the
bounds with factors $u/\lambda$ and $l/\lambda$. Check $d<1$.
Let $J_0$ use $H_0$ and $w_0=Eg_0$ in place of $H,w$ and
normalize separately. Comparing both unnormalized integrands
and their integrals yields
$$
 1/R\le dJ/dJ_0\le R,\qquad
 R=\frac{(1+\xi)(1+\eta)^2}{(1-\xi)(1-d)^2}.
$$

### Correcting all three pair constraints

For any reference product probability on three coordinates, suppose
pair residual densities $r_{12},r_{23},r_{13}$ have consistent
one-coordinate marginals $r_i$ and total mass $r_*$. Add to the
triple density
$$
 r_{12}+r_{23}+r_{13}-r_1-r_2-r_3+r_* .
$$
Integrating one coordinate verifies the exact correction. Its cost
in sup norm is at most seven times the largest pair residual.

Set $m=Dv$. The discrete pair law $J_d(i,j)$ proportional to
$C_{ij}m_i m_j$ has marginal $\pi$. Sending each label $i$
independently through the probability $B_i w_0\,d\nu/m_i$ gives
exactly $J_0$, with marginal $\mu_0$. Seek a triple density
relative to $\pi^3$ with adjacent pair densities
$P_{ij}=J_d(i,j)/(\pi_i\pi_j)$ and endpoint density 1.
Round a symmetric LP solution to rationals and deduct seven times
the maximum exact residual from its minimum. This leaves a margin
$A$ after correction. The same independent observation channels
preserve the lower bound $A$ relative to $\mu_0^3$ and give
$dJ_0/d\mu_0^2\le\max P$.

Apply the correction again for the exact adjacent laws $J$ and
independent endpoint law $\mu\otimes\mu$, still using $\mu_0^3$
as reference. Each adjacent residual costs at most
$(R-1)\max P$, each single residual at most $R-1$, the endpoint
residual at most $R^2-1$, and the total residual is zero. Thus
the final test is
$$
 A>(R-1)(2\max P+3)+R^2-1.
$$
The observed margins and correction budgets were about $0.289715$
vs $2.25\,10^{-8}$ and $0.00351542$ vs $4.32\,10^{-10}$,
respectively. This step removes the continuous approximation
and the numerical LP error. It does not estimate how either
budget changes with volume.

## 3. What would have to extend?

The hard case is many overlapping plaquettes at growing $\beta$.
Gluing triples requires compatibility of their laws on the shared
links, including the neighbor, with the true equilibrium exterior.
A useful next test would compare the best possible joint law of
the shared link from either side after conditioning on the exterior.
Independent products of square certificates do not enforce this.
