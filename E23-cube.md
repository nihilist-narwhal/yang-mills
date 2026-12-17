# E23. Which detectors survive when the spatial box grows?

[Strip result and pairing experiment](E22-strip.md) · [Integer checks and diagnostics](check_cube.js) · [Periodic criterion](E21-pairing.md)

Consider **three spatial dimensions and periodic time**, on the spatial
cube of $n$ cells per side with free spatial boundary. Put $m=n+1$.
Take isotropic SU(2) Wilson theory at fixed $n$ and fixed even time
circumference $s$ to $\beta\to\infty$ first. There are two different
questions after this limit.

1. At fixed $n$, let $s\to\infty$. Which far-slice measurements
   retain the leading fraction of the pairing defect? Six scalar
   products of smoothly weighted plaquette sums retain all of it.
   The sharp versions retain a fraction asymptotic to
   $128/(\pi^4\log^2 m)$ as $m$ then grows.
2. Let $m,s\to\infty$ together with $s/m\to c>0$. How small is
   the **full** defect? In this Gaussian control it exceeds .019
   at $c=1/2$ but lies below .019 at $c=1$. Thus changing the box
   shape on its own can make a gapless control pass a numerical test.

The [E21 criterion](E21-pairing.md) uses periodic space and time,
rotation of cycles and the specified proportions. It cannot be applied
to this free spatial box or to a different aspect ratio by substitution.
There is no statement here about a simultaneous continuum limit. The
weak-coupling expansion at fixed size loses the infrared interactions
whose accumulation is central to the physical problem.

## 1. Field-strength coordinates and spectrum

Use the product cubical complex with real cochain incidence operators
$d_0,d_1,d_2$ (vertex gradient, edge curl and face divergence).
Write $d=d_1$ and $C=dd^*$ restricted to $\mathcal F=\operatorname{im}d$.
One real copy is needed for each of three color components.

The fixed-graph saddle argument in [E22 §1](E22-strip.md) applies
with the following changes. Fix a spanning tree and let $B$ take
edge increments to the linearized non-tree loop coordinates. This
is a full-row-rank matrix with kernel $\operatorname{im}d_0$.
All plaquette products being identity implies that the connection
is gauge-trivial by simple connectivity. Thus after tree fixing the
magnetic action has only the identity minimum. The derivative of the
plaquette variables there gives a map $D$ from the non-tree coordinates
to faces with $DB=d$. Since $\ker d=\operatorname{im}d_0$, $D$ is
injective and maps onto $\mathcal F$.

In exponential coordinates this gives a positive definite quadratic
magnetic minimum. A Gaussian upper bound on each magnetic half follows
by Taylor expansion near the identity and a strictly positive action
cost on its compact complement, using that the principal coordinates
are bounded before scaling. Conditional on tree increments, each output
non-tree link still has an independent translated central density.
The same dominated convergence and Hilbert–Schmidt argument as in E22
therefore works at fixed graph. Under the linear change to scaled face
variables $X$ the electric covariance becomes
$DBB^*D^*=dd^*$, and the magnetic half-weight becomes
$\exp(-\|X\|^2/4)$. The only residual gauge action is simultaneous
SO(3) rotation of color. The heat kernel is the invariant projection
of the product Mehler kernel from E22.

Here is the full spectrum needed for the checks. On a path of $m$
vertices the edge modes are normalized sines with indices $1,\ldots,m-1$
and eigenvalues $\ell_k=4\sin^2(\pi k/(2m))$. The corresponding vertex
modes are their normalized adjoint gradients plus the constant at
index 0 with $\ell_0=0$. In product bases fix
$k=(k_1,k_2,k_3)$, and let $p$ be the number of nonzero indices.
Edge slots exist for each nonzero direction, face slots for each pair
of them. The curl acts by exterior multiplication by the vector with
components $\sqrt{\ell_{k_i}}$ on those slots, up to orientation signs.
On its image $dd^*$ is the scalar
$$
 \lambda_k=\ell_{k_1}+\ell_{k_2}+\ell_{k_3},
 \qquad\text{multiplicity }p-1\ \text{for }p\ge2.
$$
Indeed the kernel on edge slots is the line of the vector, and on
its orthogonal complement exterior multiplication multiplies norms
by the vector length. Modes with fewer than two active indices give
no physical face mode. This is an ordinary free-boundary cochain
calculation, with the linear Bianchi relations imposed.

For each spatial eigenmode the vacuum color vector is an independent
isotropic three-vector of variance $v(\lambda)=\sqrt{\lambda/(4+\lambda)}$
per component. Each Hermite degree costs energy
$\omega(\lambda)=\operatorname{arcosh}(1+\lambda/2)$ relative to
the vacuum. One retains only the global singlets.

## 2. Six measurements for the first shell

The smallest $\lambda_*=2\ell_1$ occurs for the three permutations of
$(1,1,0)$. Write $S_a$, $1\le a\le3$, for these color vectors. For
example with $u_i=\sqrt{2/m}\sin(\pi i/m)$,
$$
 S_{12}=\frac1{\sqrt m}\sum_{z=0}^{m-1}\sum_{i,j=1}^{m-1}
             u_i u_j X_{12}(i,j,z).
$$
The other orientations follow by permutation. No degree-one singlet
exists. The first nonzero energy is $2\omega(\lambda_*)$, asymptotic
to $2\pi\sqrt2/m$. The eigenspace is **six dimensional**. Write
$v_*=v(\lambda_*)$. An orthonormal basis consists of
$$
 (|S_a|^2-3v_*)/(\sqrt6\,v_*),\qquad
 S_a\cdot S_b/(\sqrt3\,v_*)\quad(a<b).
$$
These exhaust the degree-two invariants on the lowest three vectors
by rotational invariance, with higher total degree strictly more costly.

For an orthonormal first shell $f_1,\ldots,f_g$ the E22 square-root
expansion replaces $f(x)f(y)$ by $\sum_j f_j(x)f_j(y)$. The near
slices remain fully observed. Orthogonality on the near side gives
the fraction of the leading defect retained on the far side as
$$
 \eta(Y)=g^{-1}\sum_{j=1}^g\|E[f_j\mid Y]\|_2^2 .
$$
In particular the six entries of the Gram matrix of the $S_a$ suffice.
A single direction's squared length gives just $1/6$. The three
lengths together without relative angles give $1/2$.

For a gauge-invariant finite-$\beta$ implementation, parallel transport
every plaquette along a fixed tree to a common base point. Replace
$X_p$ by $\sqrt\beta$ times the imaginary quaternion part of this
based product. Take the weighted sums and read their six inner products.
All vectors rotate together. This uses the relative color frame and
requires an extensive collection of underlying plaquettes. The six
outputs are composite observables. For fixed size their rescaled
leading terms are precisely those above. Weak convergence of the
record gives a liminf bound for observed Hellinger defect and the
full defect gives the upper bound, as in E22 §4. Thus the leading
fraction one survives the ordered limits. Tree choice and large
parallel transports can matter beyond this order.

## 3. A sharp boundary loses the signal

The following comparison is inside the limiting Gaussian experiment.
Replace $u_i u_j$ by 1 in each sum and retain the Gram matrix.
These three vectors are sums of the linearized perimeter fluxes of
each stack of parallel planes, since all interior edge terms cancel.
Call them $P_a$. The pairs $(S_a,P_a)$ are independent across
orientations since each uses two nonzero indices and a constant
in the remaining direction. The squared scalar correlation within
a pair is
$$
 R_m=\frac{b_1^4 v(2\ell_1)}
  {\sum_{k,l=1}^{m-1} b_k^2 b_l^2 v(\ell_k+\ell_l)},
 \qquad b_k^2=\begin{cases}
 2\cot^2(\pi k/(2m))/m & k\text{ odd},\\
 0 & k\text{ even}.
 \end{cases}
$$
Gaussian regression on the full vectors $P_a$ predicts each of the
six normalized quadratic scores by $R_m$ times its normalized
counterpart on the $P_a$. The predictions already depend only on
their Gram matrix. Thus $\eta=R_m^2$. Even observing every oriented
plane perimeter vector separately does not improve this in the
linearized model. Subtracting the stack mean leaves only three-index
modes, jointly independent of all $S_a,P_a$.

For odd $k,l$ use $b_k^2=8m/(\pi^2 k^2)+O(1/m)$ and
$v(\ell_k+\ell_l)=\pi\sqrt{k^2+l^2}/(2m)+O((k+l)^3/m^3)$
uniformly on the indicated range. The total error in the denominator
is $O(m)$ by summing the powers with the other weights bounded by
$C m/k^2$. Replacing $\sqrt{k^2+l^2}$ by $k+l$ costs another $O(m)$
since $\sum_{k,l\ge1}\min(k,l)/(k^2l^2)$ converges. Hence the
denominator is $(4m/\pi)\log m+O(m)$ using the odd harmonic sum
and $\sum_{k\ {\rm odd}} k^{-2}=\pi^2/8$. The numerator is
$(32\sqrt2/\pi^3)m+O(1/m)$. Therefore
$$
 \eta\sim\frac{128}{\pi^4\log^2 m}.
$$

| Cells per spatial side | Sharp stack Gram fraction | Smooth Gram fraction |
|---:|---:|---:|
| 8 | 42.15% | 100% |
| 32 | 15.24% | 100% |
| 128 | 7.17% | 100% |
| 512 | 4.10% | 100% |

These are leading long-time fractions. The next section changes the
order of the time and size limits.

## 4. Fixed aspect ratio sanity check

Let $m\to\infty$ and $s/m\to c>0$ after the first Gaussian limit.
Divide the transfer by the vacuum eigenvalue. Its limiting singlet
trace at time $s$ is
$$
 Z(c)=\int_0^\pi \frac{1-\cos\theta}{\pi}
 \prod_{k}\big[(1-t_k)(1-2t_k\cos\theta+t_k^2)\big]^{-(p-1)}
 \,d\theta,\qquad t_k=e^{-\pi c|k|}.
$$
Use nonnegative integer triples with at least two nonzero entries.
To see this, insert the SO(3) Haar projection in the Hermite trace.
For one spatial mode the degree generating function on symmetric
powers of the vector representation is $\det(1-tR)^{-1}$, whose
three rotation eigenvalues are $1,e^{i\theta},e^{-i\theta}$.
The Haar class density follows from uniform unit quaternions. The
finite-size version has $t_k=\exp[-s\omega(\lambda_k)]$. Since
$\sin(\pi k_i/(2m))\ge k_i/m$ and $\omega(x)/\sqrt{x}$ is bounded
below on $[0,12]$ by a positive constant, the log products converge
by exponential domination for fixed positive $c$.

The full limiting pairing defect is $1-Z(2c)/Z(c)^2$.
[The script](check_cube.js) gives the following two **inequalities**
without relying on quadrature.

* At $c=1/2$, the six first-shell states give
  $Z(c)\ge 1+6e^{-\pi\sqrt2}>1.06$. Purity is at most the largest
  normalized weight $1/Z(c)$, so the defect exceeds .056.
* At $c=1$, let $S=\sum_k(p-1)t_k$. Positive Taylor sums through
  degree 60 for the exponential, rounded down in fixed point, with
  $\pi>3.14$ and the length rounded down to .001, give $S<.054$
  including the tail. For $\max_i k_i=l\ge9$ use $6(l+1)^2 20^{-l}$
  and the ratio bound $1/10$. There is no degree-one singlet. The
  degree-two contribution is at most $S^2$ by pairwise contraction
  of color indices. All degrees $j\ge3$ together contribute at most
  $\sum_{j\ge3}(3S)^j$, by allowing all ordered tensors. Thus
  $Z(1)-1<.009$, and $1-Z(2)/Z(1)^2\le1-1/1.009^2<.019$.

For scale only, truncated rotation integrals give about .7731,
.0502 and .00336 at $c=1/2,3/4,1$ respectively. The two inequalities
above are independent of these numerical estimates. A time elongation
can therefore be misleading even on a family with an explicit closing
gap. A detector retaining the entire first shell at long time need
not control the full thermal population at the needed aspect ratio.

## 5. What to test next

Keep the **six smooth scores** as a baseline and quantify the remaining
defect at fixed aspect. The first test on periodic space must treat
commuting flat holonomies and their zero modes explicitly. A free
cube with the tree links fixed does not have these moduli. Uniform
control in the joint physical scaling limit would require much more
than convergence for each fixed lattice.
