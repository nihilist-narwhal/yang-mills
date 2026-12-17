# Near contraction for the full transfer on an open spatial box

This is a weak-coupling result with a restricted growing-volume
window. It gives a control for the [moving-cut problem](bridge.md).
Neither a periodic spatial box nor a box of fixed physical size at
the proposed four-dimensional running coupling is covered.

## Statement

Take the cubical spatial grid $\{0,\ldots,n\}^3$, $n\ge1$, with
all its edges and elementary squares, open spatial boundary,
infinite lattice time and isotropic $SU(2)$ Wilson action.
Use $s(g)=\operatorname{Tr}(g)/2$ and weight
$\exp[-\beta(1-s(g))]$. Let $m_{n,\beta}$ denote minus the log of
the second-to-first eigenvalue ratio of the physical one-step
transfer. Set
$$
 \omega_n=2\operatorname{arsinh}\left(\sqrt{2}
                 \sin\frac{\pi}{2(n+1)}\right).
$$
As $\beta\to\infty$, allowing $n$ to vary with
$n^8\log^{3/2}(e\beta)/\sqrt\beta\to0$, one has
$$
             m_{n,\beta}=2\omega_n+o(1/n).                    \tag{1}
$$
In particular for any fixed $0<\gamma<1/16$ one can take
$n=\lfloor\beta^\gamma\rfloor$. This exponent is a sufficient
window from crude bounds, with no claim of sharpness.

For the ground-state Markov chain, the **optimal** retained
fraction of centered predictive variance over $k$ steps is
$\exp(-2k m_{n,\beta})$. This is the squared operator norm on
centered invariant functions, by the ground-state transform.
For $n\to\infty$ in the window the one-step loss is asymptotic
to $4\sqrt{2}\pi/n$ and the fraction retained over
$k=\lfloor un\rfloor$, $u>0$, tends to
$\exp(-4\sqrt{2}\pi u)$. This contraction on the scale of the
box is compatible with a **massless** limit. In particular the
calculation must not be extrapolated to an infinite-volume mass.

## 1. Exact rooted kernel

Use the spanning tree of paths going from the origin in coordinate
order 1, 2, 3. Write $v$ for the number of vertices and $r$ for
the cycle rank. In both spatial slices fix the tree links to one.
The remaining links $x,y$ have product Haar reference measure on
$G^r$, $G=SU(2)$, with simultaneous conjugation invariance on
physical states. Independent vertex gauge averaging of the
electric transfer on one side gives the following kernel on that
subspace, up to an irrelevant scalar:
$$
 \int_{h_0=1}\exp(-S)\prod_{u\ne0}dh_u,\qquad
 S=\beta\left[\frac12\sum_p(V(x_p)+V(y_p))
       +\sum_{e=(u,w)}V(x_e h_w y_e^{-1}h_u^{-1})\right],    \tag{2}
$$
where $V=1-s$. Indeed the root gauge can be absorbed by conjugating
all $y$ links under the integral against an invariant input. The
rooted kernel commutes with simultaneous conjugation. It is
symmetric by reversing time and positive as the compression to
rooted gauge invariants of the product electric convolution with
positive magnetic half factors. The convolution is positive by
the nonnegative character coefficients, or the power series for
the Euclidean exponential dot-product kernel. Strict positivity
of the kernel gives a simple leading eigenvalue with invariant
eigenfunction. The physical restriction is imposed at both ends.

Use unit quaternion exponential coordinates
$x_e=\exp(X_e/\sqrt\beta)$ with $X_e\in\mathbb R^3$ of length
less than $\pi\sqrt\beta$, identically zero on tree edges.
Likewise use $Y,H$ for $y,h$ with $H_0=0$. The omitted cut locus
is null. Write $Z=(X,Y,H)$. Remove the same constant Haar density
factor $(2\pi^2\beta^{3/2})^{-(r+v-1)}$ from the operator. After
unitary transport to Lebesgue measure the integrand is
$$
 e^{-S}J(X)^{1/2}J(Y)^{1/2}J(H),\qquad
 J(X)=\prod_e\operatorname{sinc}^2(|X_e|/\sqrt\beta)
$$
with $\operatorname{sinc}(t)=\sin(t)/t$. Extend by zero to all
coordinates outside the chart. Compare with the Gaussian kernel
$T_0$ obtained by integrating $e^{-Q}$ in $H$, where ordinary
oriented coboundaries $d_0,d_1$ act color by color and
$$
 Q=\tfrac14(\|d_1X\|^2+\|d_1Y\|^2)
                      +\tfrac12\|X-Y+d_0H\|^2.              \tag{3}
$$

## 2. Uniform relative operator comparison

Let $T_\beta$ denote the rescaled operator above. All constants
below can be chosen independent of $n,\beta$. The key estimate is
$$
 \|T_\beta-T_0\|_{\rm op}/\|T_0\|_{\rm op}
 \ \le\ C n^7\log^{3/2}(e\beta)/\sqrt\beta + O(\beta^{-2})    \tag{4}
$$
in the window of (1). The operator comparison avoids multiplying
the local Taylor error by the number of excited states.

First, globally on the chart,
$$
 \max_i |Z_i|\le C\sqrt{n S},\qquad
 \max_i |Z_i|\le C\sqrt{n Q},                                \tag{5}
$$
where $i$ indexes three-vector coordinates, and the second bound
holds throughout Euclidean space. For a spatial edge, append it to
the tree path to its tail. Commute this last step through at most
$2n$ later coordinate steps to reach the canonical path to its
head. Each commute uses one elementary square, with no repetitions.
Bi-invariance of distance bounds the edge angle by the sum of
these plaquette angles, since both tree paths have identity
holonomy. For a temporal link, follow the tree path to its vertex
of length at most $3n$. The temporal plaquettes on those edges
give successive distances from $h_0=1$. Apply Cauchy–Schwarz
and $1-\cos t\ge 2t^2/\pi^2$ on $[0,\pi]$. The additive argument
gives the bound for $Q$. In particular both actions dominate
$c\|Z\|^2/n^4$ where defined, since the dimension is $O(n^3)$.

Choose $B=C_0 n^3\log(e\beta)$ for a large absolute $C_0$. On
the union of $Q\le B$ and the chart portion with $S\le B$,
each coordinate is at most $C\sqrt{n B}$, well inside the chart
for large $\beta$. For each face, the quaternion
$\sqrt\beta(g_p-1)$ differs from its linearized imaginary
four-vector by at most $C n B/\sqrt\beta$, using the product of
at most four exponentials. Weight the vectors so that their
squared norms sum to $S$, using $V(g)=|g-1|^2/2$. The analogous
linearized norms sum in squares to $Q$. Hence
$$
 |\sqrt S-\sqrt Q|\le C n^{5/2} B/\sqrt\beta,\qquad
 |S-Q|\le C n^{5/2}B^{3/2}/\sqrt\beta .
$$
The second estimate uses that at least one square root is at most
$\sqrt B$ and the error is $o(\sqrt B)$. The absolute log of the
Jacobian product is at most $C n^4 B/\beta$. The integrands on
this union therefore differ by at most the first error in (4)
times $e^{-Q}$, adjusting $C$. After integration, pointwise
domination of the absolute kernel by a multiple of $T_0$ bounds
the operator norm by that multiple of $\|T_0\|$, by testing
against absolute values of functions.

On the complement each nonzero integrand is bounded by
$e^{-B/2}\exp(-c\|Z\|^2/n^4)$ by (5). Its integrated kernel has
Hilbert–Schmidt norm at most
$\exp(-B/2+C n^3\log(en))$ by elementary Gaussian integration.
On the other hand $\|T_0\|\ge e^{-C n^3}$ by testing with the
normalized indicator of a unit coordinate cube, integrating $H$
on another unit cube and bounding each face contribution by a
constant. As $n\le\beta$ eventually, taking $C_0$ large gives the
relative tail in (4). All comparisons survive restriction to the
common rotation-invariant subspace, which contains the top
Gaussian state.

## 3. Diagonalize before imposing the singlet condition

Integrating $H$ projects the electric quadratic form onto
$\ker d_0^*$ in edge space. The deleted root does not change
$\operatorname{im} d_0$. The projection from tree-zero cochains
onto $\ker d_0^*$ is bijective, since a gradient vanishing on
the tree vanishes everywhere and dimensions match. Changing
both spatial variables by this map costs only an overall scalar.
It leaves $d_1 X$ unchanged. For each eigenvalue $\lambda$ of
$d_1^*d_1$ on this transverse space, the scalar kernel is
$$
 \exp[-(u-w)^2/2-\lambda(u^2+w^2)/4].
$$
Its successive eigenvalue ratio is $e^{-\omega}$ with
$\cosh\omega=1+\lambda/2$, by the Hermite (Mehler) formula.
There are three color copies per spatial mode.

For clarity the smallest transverse eigenvalue is
$8\sin^2(\pi/(2(n+1)))$. Indeed the path graph vertex Laplacian
has eigenvalues $\ell_j=4\sin^2(\pi j/(2(n+1)))$ for
$j=0,\ldots,n$. Its edge Laplacian has the positive ones.
On the cubical product the one-cochain Laplacian
$d_0d_0^*+d_1^*d_1$ is the sum of the three factor Laplacians
(the mixed terms cancel by the orientation signs). At multi-index
$j$ there is one edge basis vector per nonzero coordinate, with
eigenvalue $\sum_i\ell_{j_i}$. For nonzero multi-index the
gradient occupies one dimension, leaving transverse dimension
$\#\{i:j_i>0\}-1$. The minimum thus uses two indices equal to one.

No linear excitation is invariant under the common adjoint
$SO(3)$ action. Two quanta of the least mode can be contracted
over color to give a nonzero invariant Hermite polynomial times
the ground state. Thus the second physical eigenvalue divided
by the first is exactly $e^{-2\omega_n}$ for $T_0$. By the
min–max inequality, (4) perturbs this ratio by $o(1/n)$.
The limiting ratios are bounded away from zero uniformly in
$n$, so taking logarithms proves (1).

## Scope

This is a perturbative comparison with a free finite-volume
spectrum. The required physical volumes at logarithmic running
would have sides exponentially large in $\beta$. The estimate
(4) gives no control there. Even a perfectly accurate free
comparison persisting at arbitrary size would give the wrong
large-volume conclusion for a massive theory. The stationary
calculation is also distinct from the periodic pin in
[§5](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm).
