# Four-dimensional extension at a fixed lattice size

**Candidate lemma for review.** Work on a large periodic
four-dimensional Wilson lattice with a compact connected group
and a faithful finite-dimensional unitary representation. Use
$V(g)=1-\Re\operatorname{Tr}(g)/\dim$ and weights $e^{-\beta V}$.
Take independent copies and a fixed rectangular contractible
lattice box $B$ of side lengths at least two. For a fixed choice
of local tree coordinates there is a swap of the two **residual
interior configurations**, fixing the exterior data, with mean
Metropolis rejection $O_B(\beta^{-1})$. The constants can be
uniform in ambient dyadic side $L\ge\max(4,\log\beta)$ large
enough to embed the box. They are not uniform in $B$.

The move retains the exterior-predicted part of the interior.
It is not a swap of the raw gauge field. Its role is to test how
much information remains after subtraction of a nonlinear response.
The proof uses a finite-dimensional change of variables. No
continuum construction or priority claim is assumed.

## 1. Local concentration uniform in the outer volume

Use probability Haar and $Z_L(\beta)$ for the partition function.
At $N=L^4$ sites there are $6N$ plaquettes and $4N$ links.
Gauge fixing on a maximal tree leaves $3N+1$ free Haar links.
Putting each in a ball of radius $\beta^{-1/2}$ gives
$$
 Z_L(\beta)\ge e^{-C N}\beta^{-d(3N+1)/2},\qquad d=\dim G,
$$
for $\beta\ge2$. The potential has unique minimum at identity
and positive definite Hessian there by faithfulness. Drop all
weights except the temporal plaquettes on the $L-1$ nonwrapping
steps. Fix temporal gauge on those steps. Integrate the spatial
links from the last slice backwards, each integral being
$\int e^{-\beta V/2}\le C\beta^{-d/2}$. Thus
$$
       Z_L(\beta/2)\le C^N\beta^{-3dN(1-1/L)/2}.
$$

A site-reflection chessboard bound gives
$$
 E_\beta e^{\beta V(U_p)/8}
        \le [Z_L(\beta/2)/Z_L(\beta)]^{1/N}\le C'
                                                               \tag{1}
$$
in the stated range. Here is a direct justification of the
first inequality. Mark a unit hypercube by a factor equal to the
exponential on one of its faces, and extend the *choice of face*
to every cell by successive reflections. The choice is consistent
on an even torus. Up to four cells can mark the very same plaquette,
so use coefficient $1/8$. The product over all cells then costs
at most $Z_L(\beta/2)/Z_L(\beta)$ in expectation.

For detail let $M$ be that all-cell expectation and maximize
the expectation of a subset of the factors divided by
$M^{\#\text{factors}/N}$. Across any site plane and its opposite,
condition on the in-plane links. The two halves have independent
reflected laws since no plaquette meets both open sides. A factor
on the plane can be assigned to its own cell's side. Cauchy–Schwarz
bounds the normalized expectation by the geometric mean of the
two half-duplications, whose factor counts sum to twice the
original. Thus both duplications of a maximizer maximize.
Choose a maximizer with the fewest disagreeing adjacent cell
pairs. If there is any disagreement, cut between such neighbours.
Duplicating removes disagreements on the two cutting planes
while interior disagreements double in their respective
duplications. One duplication has strictly fewer, impossible.
The two constant patterns give one. Applying this to a single
mark proves the first inequality. For the second, the spare
factor is at most $\beta^{(d/2)(3/L+1/N)}$ times a constant.

## 2. Local coordinates and the conditional kernel

Keep all boundary links (those in the boundary subcomplex)
and the exterior. All plaquettes involving a remaining link
are inside $B$. Fix a tree on the boundary, extend it to a tree
in $B$, and root it on the boundary. Denote the logarithms of
the remaining boundary links by $p$ and of the remaining interior
links by $q$, in this tree gauge. Tree gauge variables may be
kept explicitly, with the exterior and all tree links unchanged.
Conditional product Haar on the non-tree links is unchanged by
the fixed left and right gauge factors. Equivalently condition
also on the tree links before changing variables. Boundary
plaquettes can be included in the local action since they are
constant in $q$.

In this gauge every non-tree link is a based loop in the
box. Its distance to identity in a bi-invariant metric is
bounded by a box-dependent constant times the maximum plaquette
distance. Indeed fill the loop by elementary squares in the box,
express its holonomy as a finite product of conjugated plaquettes
and use the triangle inequality. By (1), leaving any fixed small
identity chart has probability $O_B(e^{-c_B\beta})$, and the
$k$th moment of the coordinate norm there is $O_{B,k}(\beta^{-k/2})$.
These are averaged estimates, with no assertion uniform over
atypically imposed boundary assignments.

Let $S(p,q)$ be the sum of the Wilson potentials in $B$. Its
$q$-Hessian at zero is positive definite. In its kernel the
linearized connection with $p=0$ has zero curl on every square,
so is a gradient by simple connectivity and vanishes in tree gauge.
By the implicit function theorem choose the nearby stationary
point $q_*(p)$ and let
$$
 L(p)=S_{qq}(p,q_*(p))^{-1/2},\qquad
               q=q_*(p)+L(p)z .
$$
The boundary-dependent Hessian is essential. The Taylor formula is
$$
 S(p,q)=S(p,q_*(p))+\tfrac12 |z|^2+C_3(z)
                               +O_B((|p|+|z|)^4),             \tag{2}
$$
where $C_3$ is the homogeneous cubic at $p=0$ in the new
coordinates. Smooth variation of its coefficients costs fourth
order. For the log volume factor of $dq$ in Haar measure one gets
$\log\det L(p)+\mathrm{const}+O_B((|p|+|z|)^2)$ since exponential
chart Haar density is even by inversion.

## 3. Swap and cost

Work in a fixed small product chart in $(p,z)$ contained in the
coordinate domain. If either sample is outside it, declare
failure and hold. Otherwise exchange $z,z'$ only, keeping
everything else fixed. This is an involution on the chart.
Use the full transformed joint density for the Metropolis ratio,
including the Haar factors. The product of the two determinants
cancels. The move need not preserve Haar volume by itself.
All separated terms in (2) cancel, including the pure cubic.
The absolute log ratio is bounded by
$$
 C_B(\beta r^4+r^2),\qquad r=|p|+|p'|+|z|+|z'| .
$$
The two-sample moment bounds thus give rejection, including
chart failures, at most $C'_B/\beta$. Detailed balance with
holding is exact. A common root frame is a coordinate choice.
The construction on link space may also be averaged over
independent Haar root rotations to act on gauge orbits.

**Where the argument stops.** A fixed number of lattice sites
shrinks in physical units. This proof loses the filling area,
the Hessian inverse, dimension factors and accumulation of
Taylor remainders as the box grows. Even a perfect residual
swap need not imply screening of the actual fields. In a
massless Gaussian model subtracting the harmonic extension
leaves independent interior fluctuations with zero rejection.
One must estimate the information carried by the subtracted
response itself. That is the quantity to test next.

## 4. Conditional information on the chart

There is also a squared saving. Condition one sample on the
product chart, and call the retained data $b$ (including $p$)
and the exchanged data $z$. Write $P$ for their joint law,
$Q=P_b\otimes P_z$, $R=P\otimes P$ and $R'$ for its image by
exchange. The chart is a product in these variables. Direct
integration of the log density ratio gives
$$
 D_{\rm KL}(R\Vert R')=2[D_{\rm KL}(P\Vert Q)+D_{\rm KL}(Q\Vert P)] .
$$
Indeed the two original pairs each have law $P$ and the two
crossed pairs have law $Q$ under $R$. Marginal log densities
cancel. Put $\ell=\log(dR/dR')$. By the involution and
$|\tanh(x/2)|\le |x|/2$,
$$
 D_{\rm KL}(R\Vert R')=\tfrac12\int \ell(dR-dR')
                    \le \tfrac14\int \ell^2(dR+dR')
                    =\tfrac12 E_R\ell^2=O_B(\beta^{-2}).
$$
Here the eighth moment follows from §2, and conditioning on
the chart costs a bounded factor for large $\beta$. Thus the
mutual information between the retained data and the transformed
residual on the chart is $O_B(\beta^{-2})$. The definition of
the residual itself uses the boundary. This is not a bound on
mutual information between the original two regions.
