# A disagreement can survive a whole-box coupling

[Map](proof-map.md) · [Update experiment](redraw.md) · [Checks](check_disagreement.py)

**Finite Wilson limit.** Exact agreement on a newly updated
overlap is a poor measure of the survival of a physical signal.
Even the best joint update can leave a positive density of
different gauge-invariant readings at depths growing in lattice
units. The depth proved here vanishes in physical units.

## 1. Experiment

Use the isotropic SU(2) torus and size assumptions of
[patch.md §1](patch.md#1-statement), with
$n=\lfloor\beta^{1/64}\rfloor$. Start at equilibrium $X$. Redraw
the contents of $A$ conditionally on its exterior to obtain $X'$.
Given both fields, couple the next redraw of $B$ in the two copies
**arbitrarily**, with each correct heat-bath marginal. Call the
outputs $Y,Y'$. A raw pin can be kept if it misses the updates
and is averaged in the initial equilibrium law.

Assume a flat part of the boundary of $B$ passes through the
interior of $A$, with a neighborhood of side $R\asymp\beta^{1/1024}$
at distance at least $3n$ from the exterior of $A$ and away from
the other faces of $B$. This includes ordinary overlaps of boxes
of fixed physical size at logarithmic running. Place $m\asymp
(R/h)^3$ disjoint pairs of cubes of $h^4$ parallel 01 plaquettes
across the face, normal direction 3. Here $1\le h=o(R)$ is
integer. Align each pair tangentially and separate its starts
by $3h$ in the normal direction. Place the inner slab at depth
at least $h$ and the outer slab strictly outside. A shift of the
nearest outer layer to distance one and the nearest inner layer
to distance $2h$ works. Pack with tangential pitch $2h+2$.

For each little cube transport its plaquettes along internal
paths of length $O(h)$ to a common base. Measure
$$
 T=\exp\left(-\left|h^{-2}\sqrt\beta\sum_p
          \operatorname{Im}P_p^{\rm based}\right|^2\right).
$$
This lies in $[0,1]$ and is gauge invariant. Denote the inner
readings by $I_j$ and the outer ones by $O_j$.

There is a constant $d>0$, uniform over all such couplings, with
$$
 \Pr\left(\frac1m\sum_j |I_j(Y)-I_j(Y')|\ge d\right)\longrightarrow1 .
                                                                    \tag{1}
$$
In particular a binary disagreement tag on that inner array
survives with probability tending to one. The constant can be
very small. No long path of disagreement is asserted.

## 2. True pairs versus mixed pairs

The pairs $(I(Y'),O(X'))$ have the joint equilibrium law since
$O(X')=O(Y')$. The mixed array $(I(Y),O(X'))$ is asymptotically
a product of its two marginals in total variation. Indeed given
the exterior of $A$ the two input interiors are independent, and
the conditional marginal of $Y$ uses only $X$. The outer patch
in $X'$ has vanishing information about the exterior of $A$ by
[patch.md (1)](patch.md#1-statement), since $R^4\log\beta/n=o(1)$.
Use data processing and Pinsker. This reasoning works regardless
of how the joint draw depends on the two exteriors.

For a joint equilibrium patch of side $O(R)$ use the local
Gaussian comparison of [tensor.md (6)](tensor.md) and the
bounded-variance potential in [noise-loops.md §2](noise-loops.md).
The ambient $n$-box packing may be restricted to its middle half,
retaining a constant fraction of the copies and clearance of
order $n$. The comparison has $o(1)$ total variation error.
In it, scaled imaginary plaquettes can be replaced in the
readings by three independent colors of the linear curl $F$.
Indeed Taylor's formula along each based loop gives a mean
error $O(h^2/\sqrt\beta)$ per scaled plaquette by the bounded
second moments of the potential. Each reading therefore has
mean absolute error $O(h^4/\sqrt\beta)=o(1)$ by Lipschitz
continuity. This suffices for empirical averages. For the
mixed law use independent copies of the same Gaussian reference.

## 3. The correlated color measurements

For one color the slab sum has coefficient vector of unit norm.
The free curl covariance is an orthogonal projection. It can
be replaced for each slab pair by its infinite-lattice version
with entry error $O(h^2/n^2)$. To see this, apply the two
projections to the same unit source in the ambient cube. Their
difference is closed and co-closed in the interior since each
projection has the source's codifferential there. Its components
are lattice harmonic, with total squared norm at most four in
the cube. The interior lattice mean value bound gives $O(n^{-2})$
pointwise on the patch. Pair with the other unit slab, whose
one-norm is $h^2$.

The infinite 01 multiplier is $(\lambda_0+\lambda_1)/\sum\lambda_j$,
$\lambda_j=4\sin^2(t_j/2)$. Symmetry of the four equal interval
weights makes the variance $1/2$. The paired covariance $c_h$
is strictly positive, uniformly in $h$. Integrate the normal
frequency first. With $a=\lambda_0+\lambda_1$ and
$2(\cosh k-1)=a+\lambda_2$ the remaining integrand on normalized
tangential frequency measure is
$$
 \prod_{j=0}^2\frac{|\sum_{l=0}^{h-1}e^{ilt_j}|^2}{h}
 \ \frac{a}{2\sinh k}\,
 \frac{e^{-(2h+1)k}}{h}\left(\frac{1-e^{-hk}}{1-e^{-k}}\right)^2 .
$$
This follows from the inverse one-dimensional massive lattice
Laplacian. On $1/(2h)\le t_j\le 1/h$ the three interval weights
are each of order $h$, the middle factor is of order $1/h$ and
the final factor of order $h$. The region has volume of order
$h^{-3}$ and all other contributions are nonnegative.

For three colors the joint expectation of $I_j O_j$ thus exceeds
the independent one by
$$
                    (4-4c_h^2)^{-3/2}-1/8+o(1),
$$
uniformly bounded away from zero. The empirical mean concentrates
in both reference experiments. All the slab vectors are orthonormal
within the full face space, so the covariance norm is at most
one. The squared Euclidean Lipschitz constant of the average of
the products is $O(1/m)$. Gaussian Poincaré gives the same bound
on variance. Transfer the concentration as in §2. Subtract the
mixed statistic from the true one, using the **same** outer
readings $O_j(X')$ bounded by one. This proves (1).

## 4. What this rules out

The result blocks a uniform small-probability estimate for
transmitting **any** discrepancy to the updated overlap, even
after discarding a growing microscopic collar. It does not
rule out weighted disagreements, coupling the central physical
cores, or contraction after many steps. In particular the
detector need have no overlap with a physical slow mode.

`check_disagreement.py` integrates the reduced symbol, checks small
sizes against a four-dimensional periodic sum and verifies the
color formula by Gaussian quadrature. At $h=32$ it gives
$c_h\simeq0.001238$ and excess $2.87\times10^{-7}$. This is a
limit test with a small signal, not an efficient numerical
classifier on accessible lattices.
