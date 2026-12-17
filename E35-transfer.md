# E35. A strong-coupling physical gap for compact simple groups

[Sharp plaquette inequality](E34-sharp.md) · [Invariant Hessians](E29-ward.md) · [Gaussian observation](E30-transfer.md)

Use a compact connected group with simple Lie algebra, a faithful
finite-dimensional unitary representation $R$ of dimension $N$, and
a bi-invariant metric. Write
$$
 |a|_R^2=N^{-1}\operatorname{tr}(dR(a)^*dR(a))=\ell |a|^2,\qquad
 \|\operatorname{ad}_a\|_{\rm HS}^2=C_{\rm ad}|a|^2.
$$
The constants are positive by simplicity and invariance. Use the
isotropic Wilson action $\beta\sum_p(1-\operatorname{Re}\operatorname{tr}R(U_p)/N)$,
one square per coordinate pair per site, $\beta>0$.
Spatial boundary conditions are periodic, with each period at least
three. Time is taken infinite at fixed spatial volume.

**Theorem.** In Euclidean dimension $d\ge2$ put
$$
 \kappa=C_{\rm ad}\left(\frac14+\frac1{2d}\right)-4d\ell\beta .
$$
If $\kappa>0$, the physical transfer gap in lattice units satisfies
$$
 m\ \ge\ 2\operatorname{arsinh}\sqrt{\frac{\kappa}{4d\ell\beta}}. \tag{1}
$$
This lower bound is uniform in the spatial periods. It applies to
the gauge-invariant transfer at fixed lattice coupling. It does not
construct a continuum theory or cover the asymptotically free limit.

For SU($N$) in the defining representation take $|X|^2=2\operatorname{tr}(X^*X)$.
Then $\ell=1/(2N)$, $C_{\rm ad}=N$ (diagonalize $X$ and sum squared
eigenvalue differences on off-diagonal entries). The sufficient range
is
$$
                \beta<\frac{N^2(d+2)}{8d^2}.
$$
In particular in four dimensions for SU(2), $\kappa=3/4-4\beta$,
the denominator inside (1) is $4\beta$, and $\beta<3/16$ suffices.

## 1. Invariant Euclidean Poincaré inequality

The E29 star test works with the Lie bracket in place of the vector
product. At vertex $v$ write $K_v$ for infinitesimal gauge rotations,
$Z=\nabla f$, $H=\nabla^2 f$, $D_v=H K_v$ for an invariant $f$.
In outward frames $D_v b$ has entries $[b,z_e]/2$.
Thus $\sum_v\|D_v\|_{\rm HS}^2=(C_{\rm ad}/2)|Z|^2$. The test
$B=\sum_v\operatorname{sym}(D_vK_v^*)$ has
$$
 \langle H,B\rangle=(C_{\rm ad}/2)|Z|^2,\qquad
 \|B\|_{\rm HS}^2=\frac{C_{\rm ad}}{16}
 \sum_v\sum_{e,f\ni v}|z_e-z_f|^2=\frac{C_{\rm ad}}4(2d)|Z|^2.
$$
Here the graph is simple and the outward sum vanishes. Hence the
invariant Hessian costs at least $C_{\rm ad}|Z|^2/(2d)$.
The group Ricci tensor contributes $C_{\rm ad}/4$. Apply E34 to
the action term in integrated Bochner. The generator preserves
invariants, and on the connected compact product its zero modes
are constants. Applying the resulting inequality to its invariant
eigenfunctions gives Poincaré constant at least $\kappa$ on every
periodic space-time torus with periods at least three.

## 2. The physical step and the derivative constant

Embed a link as $R(g)/\sqrt N$ in the real Hilbert space of complex
matrices with real Frobenius product. Its norm is one and the norm
of the derivative on a unit group tangent is $\sqrt\ell$. Left and
right multiplication are orthogonal. The temporal kinetic kernel
is a product of $\exp(\beta\langle x,y\rangle)$ up to a scalar,
positive semidefinite by expansion in tensor powers. Magnetic
half-weights multiply on each side. Integrating temporal links
projects to site gauge invariants. The physical kernel is continuous
strictly positive with simple top. This verifies the transfer
hypotheses used in [E30](E30-transfer.md).

For a nonvacuum ratio $0<r=e^{-m}<1$ use E30's centered unit
eigenfunction and observation of two adjacent embedded spatial
slices, with the second parallel transported to the first.
The cancellation in the Gaussian observation uses only constant
norms, so E30 (2)–(3) hold unchanged. In particular the sum $F_n$
of $n$ conditional readings has asymptotic variance per term at
least $4r^2/(1-r^2)$, and the mean squared derivative per reading
in the ambient sum coordinates is at most $\beta r(1-r)/(1+r)$.

For clarity, improve the differential estimate in E30. Each output
is a sum of one link and a three-link transport. Its four inputs
are two spatial links and two temporal ones. Split its derivative
into these two groups. Over all steps, a spatial input occurs at
most twice, and a temporal one at most $2(d-1)$ times. Cauchy–Schwarz
within each pair then gives for the stacked differential
$$
 \|DS(X)\|\le 2\sqrt\ell\,\|X_{\rm sp}\|
            +2\sqrt{(d-1)\ell}\,\|X_{\rm time}\|
 \le\sqrt{4d\ell}\,\|X\|.
$$
This gives squared cost four in the SU(2) four-dimensional case,
improving the earlier six. Apply the Euclidean inequality for fixed
$n$ on a long torus and take its time length to infinity, then
$n\to\infty$. We obtain
$\kappa\,4r^2/(1-r^2)\le 4d\ell\beta r(1-r)/(1+r)$, which is (1).

## 3. Normalization check against Shen–Zhu–Zhu

[arXiv:2204.12737v1, §1.1, (1.1)–(1.3) and Corollary 1.6](https://arxiv.org/pdf/2204.12737v1)
uses $N\beta_{\rm SZZ}\operatorname{Re}\sum_p\operatorname{Tr}Q_p$
in the exponent with a single orientation. Thus our fundamental
SU($N$) coupling equals $N^2\beta_{\rm SZZ}$. Their stated
sufficient hypothesis for SU($N$) is $|\beta_{\rm SZZ}|<1/[16(d-1)]$.
In $d=4$ this is $1/48$, compared with $3/64$ for (1), a factor
$9/4$ in the endpoints. In the SU(2) convention these endpoints
are $1/12$ and $3/16$.

The comparison is of sufficient hypotheses for related results.
Their paper treats infinite-volume uniqueness, stochastic dynamics
and correlation decay among other conclusions. We prove the stated
finite-spatial-volume transfer bound on the physical sector. We
do not claim the other conclusions over the enlarged range or a
best-known threshold.
