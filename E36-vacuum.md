# E36. Pointwise vacuum curvature fails at every stride

[Independent finite-stride argument, §B](https://github.com/nihilist-narwhal/yang-mills/blob/9f20d8e9dfa88e873f3df2a23cb8b80f12b57358/independent/06-conjecture-h-and-e33.md) · [Bridge recursion](E31-bridge.md) · [Checks](check_sharp.py)

The independent branch proposes lower-bounding the curvature of the
one-sided Wilson transition, including the vacuum. We can complete
the root-selection argument in that note. But the suggested
**pointwise curvature** test fails at weak coupling for every
stride, even with the exact weighted quotient Ricci tensor.

Use the isotropic four-dimensional SU(2) Wilson action in E29
radius-two units, with periodic spatial side $L$. Write $K_s=T^s$
for the unnormalized physical kernel relative to pushforward Haar
on gauge orbits, $\psi$ for its positive ground vector and
$P_s(a,dx)\propto K_s(a,x)\psi(x)\,dx$. The following is a statement
about those specific coordinates and reference measure.

**Theorem.** Fix $\beta>13/25$. On all sufficiently large even
spatial cubes there is a regular slice $x$ and unit horizontal
direction $Z$, independent of the stride and the conditioning
fields, such that for every $s,t\ge1$ and $a,b$,
$$
 \begin{aligned}
 (\operatorname{Ric}_\infty-\nabla_x^2\log[K_s(a,x)\psi(x)])[Z,Z]&<0,\\
 (\operatorname{Ric}_\infty-\nabla_x^2\log[K_s(a,x)K_t(x,b)])[Z,Z]&<0.
 \end{aligned}                                                 \tag{1}
$$
The same holds for $\psi^2$. Here $\operatorname{Ric}_\infty$ is
the quotient Ricci tensor weighted by orbit volume, before adding
the displayed log density. The threshold is only sufficient.
The example has abnormally high magnetic action. It disproves a
uniform pointwise curvature hypothesis, **not** a local Poincaré
inequality, mass gap, or the averaged test of E32.

## 1. A bound from the first temporal layer only

Every function $F(x)=K_s(x,b)$ or $\psi(x)$ can be written
$$
 F(x)=e^{-\beta S_{\rm sp}(x)/2}\int e^{\beta x\cdot y}\,\nu(dy)
$$
up to a constant. The positive finite measure includes the first
temporal gauge rotation, all further propagation and magnetic
weights. For $\psi$ use its eigenvector equation. Links in the dot
product are unit quaternions. Along the product geodesic generated
by $Z$, $x_e''=-|Z_e|^2x_e/4$. The variance of the differentiated
score in the log integral is nonnegative, so
$$
 \nabla^2\log F[Z,Z]\ \ge\
 -\tfrac{\beta}{2}\nabla^2 S_{\rm sp}[Z,Z]-\tfrac{\beta}{4}|Z|^2. \tag{2}
$$
For horizontal velocities the product and quotient Hessians of
basic functions agree. Thus no length of propagation can remove a
sufficiently negative magnetic endpoint Hessian in this test.

## 2. A regular nearly extremizing field

Start with central $\pi$-flux links from [E34](E34-sharp.md) on an
even $L^3$ torus, $L\ge4$. Multiply each wrapping link in direction
2 by $\mathbf i$ and each wrapping link in direction 3 by $\mathbf j$
in quaternion notation. The two winding holonomies have common
centralizer $\{\pm1\}$, so this is a regular orbit. The adjoint
transport is flat. Each square is $-1$ except the $23$ squares
crossing both seams, where it is $+1$.

In outgoing link frames write $D_i=T_i-1$ with $T_i$ the forward
covariant shift in the adjoint bundle. They commute and are normal.
Use the color $\mathbf k$ of boundary signs $(+,-,-)$ and the field
$$
 h(x)=\mathbf k\,(-1)^{x_1+x_2+x_3}
 \sin(\pi(x_2+1)/L)\sin(\pi(x_3+1)/L)
$$
on coordinates from 0 to $L-1$. Then $D_1^*D_1h=4h$ and
$D_i^*D_i h=4\cos^2(\pi/(2L))h$ for $i=2,3$. Take
$Z=(0,D_3^*h,-D_2^*h)$ and normalize. It is horizontal since
$\sum_i D_i^* Z_i=0$. Its $23$ curl is proportional to $h$,
so vanishes on the exceptional squares. The squared curl on this
unit vector is $4+8\cos^2(\pi/(2L))$, by expansion or the flat
Hodge identity. The central plaquette formula therefore gives
$$
 \nabla^2 S_{\rm sp}[Z,Z]= -h_L,\qquad
 h_L=1+2\cos^2(\pi/(2L))\longrightarrow3.                     \tag{3}
$$
This realizes nearly worst curvature without the singular stabilizer
of the all-central background.

## 3. Upper-bound the actual quotient contribution

Let $K$ here denote the infinitesimal site gauge map and $G=K^*K$.
It is invertible at this orbit. Lift a local base function with
gradient $Z$ and zero base Hessian at the point. Its product
Hessian $H$ has zero horizontal-horizontal block and $HK=D_Z$,
where $D_Z$ is the prescribed star derivative from E29. Hence
$$
 \operatorname{Ric}_\infty[Z,Z]=\tfrac12+\|H\|_{\rm HS}^2
 \le \tfrac12+2\,\operatorname{tr}(D_Z G^{-1}D_Z^*).
$$
Indeed $K G^{-1/2}$ is an orthonormal vertical frame, and doubling
the vertical column cost counts every Hessian block at least once.
The identity follows by comparing the weighted base and product
Bochner formulas on the lift.

For the oriented edge $e=(v,w)$, the star derivative on site field
$\xi$ is $(\xi_v+\operatorname{Ad}_{U_e}\xi_w)\times Z_e/2$.
This follows by differentiating the two endpoint gauge actions,
or transforming the reverse outward frame back to the source.
Thus only the two colors perpendicular to $\mathbf k$ contribute.
For either, $G$ is the scalar lattice Laplacian with at least one
antiperiodic direction. The diagonal of $G^{-1}$ tends to $g_0$
and each signed nearest-neighbor entry tends to $g_1$, uniformly
over edges, where
$$
 g_0=\int_{[-1/2,1/2]^3}
 \frac{dp}{4\sum_i\sin^2(\pi p_i)},\qquad
 g_1=g_0-1/6.
$$
Indeed the entries are the shifted Fourier sums with numerators
one and $\cos(2\pi p_i)$ respectively. The shift by half a mesh
in a twisted direction avoids zero. The contribution from $|p|<r$
is $O(r+1/L)$ by annular counting and the bound $C/|p|^2$.
The neighbor identity follows by symmetry and the Laplacian equation.
For each color the sum of the two endpoint variances plus twice
the signed covariance tends to $2g_0+2g_1$. Summing the two colors
and including the factors $2/4$ gives
$$
 \operatorname{Ric}_\infty[Z,Z]\le \tfrac12+2g_0+2g_1+o(1)
 =\tfrac16+4g_0+o(1)<1.30+o(1).                               \tag{4}
$$

For an elementary numerical bound let $p_{2n}$ be the return
probability of the simple cubic walk. By Fourier expansion and
bipartite symmetry $6g_0=\sum_{n\ge0}p_{2n}$.
Counting the three step pairs gives
$$
 p_{2n}=36^{-n}\binom{2n}{n}\sum_{j=0}^n\binom nj^2\binom{2j}j .
$$
The sum through $n=64$ is less than $1.46$ by exact arithmetic.
On the positive part of the walk symbol $\sum_i\cos t_i/3$, use
$1-\cos t_i\ge2t_i^2/\pi^2$ and a Gaussian integral. By symmetry
$p_{2n}\le2(3\pi/(16n))^{3/2}$ for $n>0$.
The remaining sum is at most $4(3\pi/16)^{3/2}/8<0.23$.
This suffices for (4).

Finally (2)–(3) for **two** factors give a lower log Hessian
$\beta(h_L-1/2)\to5\beta/2$. Compare to (4) to prove (1).
The strict deficit persists on a neighborhood by continuity.
In particular neither changing the stride nor retaining the full
orbit-volume correction rescues this global lower-bound strategy.

## 4. Resolve the larger-root issue where curvature does work

Let $A=A_s$ and $B=B_s$ be the worst-case E31 constants. Suppose
$A>2B\ge0$. For any two exterior fields consider a midpoint law
proportional to $K_s(a,x)K_{ns}(x,b)$. Its curvature is at least
$h_n$ with
$$
 h_1=A,\qquad h_{n+1}=A-B^2/h_n.
$$
Indeed expose the next slice on the right. Its conditional law has
the $n$-step bound, hence invariant Poincaré constant at least $h_n$.
The covariance term in the log Hessian of the right convolution
costs at most $B^2/h_n$. The two adjacent pure Hessians are covered
together by $A$. This proves the induction without varying $\beta$.
The recursion decreases to the larger root
$(A+\sqrt{A^2-4B^2})/2$. Normalized kernels converge at fixed
volume to a positive multiple of $\psi(x)\psi(b)$ in two derivatives
by compact spectral convergence with one smoothing factor at each
end. Thus the one-sided transition inherits the larger root.
This fills the selection step in the independent note subject to
its curvature hypotheses. Equations (1)–(4) explain why those
hypotheses are insufficient as a weak-coupling strategy.
