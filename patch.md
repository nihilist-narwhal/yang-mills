# How much of a persistent signal can one Wilson patch read?

[Campaign map](proof-map.md) · [Fixed-pin trajectory](fixed-pin.md) ·
[Finite checks](check_patch.py)

**Finite-lattice theorem.** On the isotropic four-dimensional SU(2)
Wilson torus, a growing microscopic patch has vanishing mutual
information with the whole field beyond a larger buffer. The
estimate includes all its link variables and arbitrary decoders.
It uses the fundamental Wilson action and no external construction
estimates. Its application to cutoff words uses the bounded
approximation hypothesis in [fixed-pin.md §1](fixed-pin.md#1-setup-and-hypotheses).

The mechanism is a surface bound for relative entropy and a
comparison to a Gaussian with **correlated** local fields. Counting
the boundary alone would fail for a common bit copied throughout
a box. The Gaussian comparison controls how much the same boundary
information can be counted repeatedly in the interior.

## 1. Statement

Use product probability Haar and weights
$\exp[-\beta\sum_p(1-\operatorname{Re}U_p)]$ in unit quaternion
notation, equivalently the real half trace. Take
$n=\lfloor\beta^{1/64}\rfloor$, with $\beta$ sufficiently large,
and torus side $L\ge n^2$ in lattice units. A cube of side $k$
has $k$ vertices along each axis. Let $A$ be all internal links
of such a cube, $2\le k\le n/2$. Let $D$ contain all links with
both endpoints at periodic sup distance at least $2n$ from the
cube. We use precisely this far set or any subset. In nats,
$$
              I(U_A;U_D)\le C\, k^4\log\beta/n .                 \tag{1}
$$
For instance $k=\lfloor n^{1/5}\rfloor$ works. All constants
are uniform in $L$. The powers are deliberately conservative.

**What this can exclude.** A bounded bit readable from a patch
and a remote pin cannot have substantial new correlation with a
far variable after conditioning on the pin. Section 5 treats
unbounded normalized prediction functions. The bound does not
cover a fixed nonzero physical diameter or an extensive collection
of patches. It makes no claim of exponential mixing.

## 2. Boundary information and the open box

For a box $B$ of side $n$ write $U_B$ for its internal links,
$Y$ for all other links, $\mu$ for the torus law and $\nu_B$
for the free law using only plaquettes contained in $B$.
Write $Z_B$ for the free partition function. We will show
$$
 E_Y D_{\rm KL}(\mu_{B|Y}\Vert\nu_B)
    =I(U_B;Y)+D_{\rm KL}(\mu_B\Vert\nu_B)\le C n^3\log\beta .   \tag{2}
$$

First, the density of any $r$ links conditional on all others
is at most $(C\beta)^{3r}$ relative to product Haar. Around a
maximizer vary each chosen link by at most $1/\beta$. Each
link occurs in six plaquettes, so the log weight drops by at
most $Cr$ on a set of Haar volume at least $(c/\beta)^{3r}$.
This also bounds densities given any subset of the complementary
links by averaging. Only $O(n^3)$ boundary links in $B$ enter
plaquettes crossing its boundary. They screen the rest of
$B$ from $Y$. Hence the mutual information in (2) is at most
the average conditional relative entropy of these boundary
links to Haar, at most $C n^3\log\beta$.

For the other term pack the torus with $M=\lfloor L/n\rfloor^4$
disjoint translates of $B$. The number of links outside the
boxes is $O(Mn^3)$, including leftover strips since $L\ge n^2$.
Compare the torus to the product of the open box laws and
Haar on remaining links. Its relative entropy is at most
$M\log Z_B-\log Z_L$ by nonnegativity of omitted actions,
and at least $M D_{\rm KL}(\mu_B\Vert\nu_B)$ by translation
invariance and entropy subadditivity.

Here is the needed partition bound,
$$
                  Z_L\ge Z_B^M e^{-CMn^3\log\beta}.             \tag{3}
$$
Require every remaining link and every link on a box boundary
to lie within $1/\beta$ of the identity. Each omitted plaquette
then has all four links in those sets, so its weighted action
costs at most $C/\beta$. The Haar cost off the boxes is within
the stated budget. It remains to check that forcing the boundary
under the **free** law costs at most $C n^3\log\beta$ per box.
This is a lower probability estimate, which does not follow
from the density upper bound. We prove it next.

## 3. A free Gaussian comparison with explicit size losses

Choose any spanning tree in $B$. Rooted vertex frames other
than the root are independent Haar, independent of the tree-gauge
chords. This follows by changing the tree links to successive
frames, then multiplying each chord on the two sides by fixed
frames. Use scaled principal logarithms $x_e=\sqrt\beta\log U_e$
on the chords in tree gauge, with tree coordinates set to zero.
Write $d$ for oriented plaquette curl. Use the Gaussian law
$\gamma$ of density proportional to $\exp(-\|dx\|^2/2)$ on all
chord coordinates in $\mathbb R^3$ per chord.

Each fundamental loop has length at most $C n^4$. Slide the
loop to the low face along one coordinate by plaquette strips
of width at most $n$, and repeat in the remaining coordinates.
The projected length never increases. This fills the loop
with at most $C n^5$ plaquettes counted with multiplicity.
Thus for linear fields each chord is a sum of signed curls.
For the group the corresponding distance is bounded by the
sum of plaquette distances, by the bi-invariant triangle
inequality applied to the successive path changes.

In particular $d$ is injective. Under $\gamma$, $dx$ has the
covariance of orthogonal projection onto $\operatorname{im}d$,
so every chord component has variance at most $C n^{10}$
by the filling bound. The largest eigenvalue of the entire
covariance is at most $C n^{14}$ by its trace.

Let $G$ be the chart $\max_e|x_e|\le n^8$. Under $\gamma$ its
complement costs at most $C n^4 e^{-c n^6}$. Under $\nu_B$
leaving the chart requires at least one plaquette distance
$\ge c n^3/\sqrt\beta$, by the group filling bound. The
unnormalized weight there is at most $e^{-c n^6}$.
Restricting every raw link to distance $1/\sqrt\beta$ gives
$Z_B\ge e^{-C n^4\log\beta}$. Thus
$\nu_B(G^c)\le e^{-c' n^6}$ for all sufficiently large $\beta$.

On the chart the uniform error in the action relative to
$\|dx\|^2/2$ is at most $C n^4 n^{24}/\sqrt\beta=O(n^{-4})$
by the cubic Taylor remainder of each four-link potential.
The nonconstant log Haar Jacobian costs $O(n^{20}/\beta)$.
Comparing the two chart masses also controls the normalizing
constants. With the independent frames included on both sides,
$$
            |\log(d\nu_B/d\gamma)|\le C n^{-4}\quad\text{on }G. \tag{4}
$$
Here the density ratio uses the scaled logarithm coordinates.
For a map from the full Gaussian space back to links use
exponentiation everywhere, including outside $G$.

To finish (3), restrict the frames of boundary vertices to
distance $1/(4\beta)$ of identity and the scaled coordinates of
boundary chords to norm $1/(4\sqrt\beta)$. These suffice for
the required boundary link event. The frame cost is at most
$C n^3\log\beta$. The Gaussian marginal on the selected
coordinates has dimension $r=O(n^3)$ and covariance norm at
most $C n^{14}$. It is the image of $r$ independent standard
normals by a map of norm at most $C n^7$. Requiring their
Euclidean norm to be at most $c/(\sqrt\beta n^7)$ costs at
most $C n^3\log\beta$ in negative log probability. Subtracting
$\gamma(G^c)$ leaves at least half that probability for large
$n$. Apply (4). This proves (3) and hence (2).

## 4. Spending the boundary budget only once

Pack $B$ with $J=\lfloor n/k\rfloor^4$ disjoint vertex cubes
$A_i$ of side $k$. Choose the large tree to contain a spanning
tree of each patch, possible since their union is a forest.
A chord internal to a patch closes along its **own** tree.
In the Gaussian representation each such coordinate is a
linear functional of $dx$ with coefficients supported on the
patch plaquettes.

There is a subtlety. Disjoint fillings alone do not give
independence since the curl covariance is a projection.
Instead use each entire local linear curl $R_i dx$, where $R_i$
restricts to the plaquettes of $A_i$. These variables determine
the tree-gauge patch chords by the local fillings, and together
with the patch vertex frames determine its raw links.

**Uniform local covariance.** Let $\mathcal C_i$ be the space
of exact curls within the patch. On that space the covariance
$\Sigma_i=R_i P R_i^*$, $P$ the projection onto global curls,
satisfies
$$
                      c I\le\Sigma_i\le I .                   \tag{5}
$$
To see this, any $w\in\mathcal C_i$ has a patch potential $u$
orthogonal to gradients, with $\|u\|_2\le C k\|w\|_2$. Indeed
the one-cochain Laplacian on a cubical product is the sum of
the path Laplacians on its factors, with degree one on the
edge direction and zero on the others. Cross terms cancel by
orientation signs. The path edge Laplacian has lowest eigenvalue
$4\sin^2(\pi/(2k))$, by the Dirichlet sine basis. On the
gradient complement the quadratic form is precisely the curl
norm squared.

Extend $u$ to a collar of width $k$ by folding the lattice
back onto the cube by successive coordinate reflections,
pulling back edge orientations as well. Curl commutes with
this pullback, and the multiplicities are bounded by a dimension
constant even for $k=2$. Multiply the extended edges by a
cutoff equal to one on patch edges, zero at distance $k$,
with oscillation at most $C/k$ across each plaquette. One may
use the distance of the edge midpoint to the geometric cube
and fold on the whole lattice before the cutoff. Subtracting
a common value of the cutoff in each plaquette gives an
extended curl $W$ with
$\|W\|_2\le C(\|w\|_2+k^{-1}\|u\|_2)\le C'\|w\|_2$.
Restrict to $B$ and return the potential to tree gauge by
subtracting a gradient. Since $R_i W=w$,
$\|w\|^2=\langle P R_i^*w,W\rangle$, proving (5).

**Entropy inequality.** Represent the global curl by a standard
Gaussian on its range. Whiten the patch restrictions there,
$T_i=\Sigma_i^{-1/2}R_i|_{\operatorname{im}d}$. Then
$T_iT_i^*=I$ on $\mathcal C_i$ and
$\sum_i T_i^*T_i\le C I$ by (5) and disjointness. For any law
$\rho$ relative to this standard Gaussian,
$$
 \sum_i D_{\rm KL}((T_i)_*\rho\Vert(T_i)_*\gamma)
       \le C D_{\rm KL}(\rho\Vert\gamma).                    \tag{6}
$$
For completeness, run the Ornstein–Uhlenbeck semigroup with
generator $\Delta-x\cdot\nabla$ on the density. Each projection
commutes with this evolution since its rows are orthonormal.
The projected log-density gradient is the conditional mean
of $T_i$ applied to the full log-density gradient under the
evolved law, by Gaussian disintegration. Jensen bounds the
sum of the relative Fisher informations by $C$ times the full
one. Integrate in time, using integration by parts for the
entropy derivative and convergence to the constant density.
One may first use smooth bounded densities bounded below,
then truncate, normalize, smooth and take lower limits on the
left, with convergence of the full entropy on the right.

Independent frame variables may be included. Apply the chain
rule for entropy conditioned on the entire curl, tensorize the
frame entropy on the disjoint vertex sets (the root is fixed),
then condition down to the corresponding patch curl by convexity.
Thus (6) also holds after adjoining each patch's frames. Mapping
to raw links gives the same inequality for the output relative
entropies by data processing.

**Control outside the chart.** By (2) and the binary event
bound $p\log(1/q)\le D_{\rm KL}+\log 2$, the actual probability
$\pi=\mu_B(G^c)$ is $O(n^{-3}\log\beta)$. Use a binary variable
$J_0$ for chart membership. For the good branch the averaged
relative entropy of $\mu_{B|Y,G}$ to $\gamma$, weighted by
$\Pr(G)$, is $O(n^3\log\beta)$ by (2), the chain rule splitting
$\nu_B$ at $G$, and (4). For the bad branch compare instead
to product Haar on the raw links. The weighted entropy is at
most
$$
 C\pi n^4\log\beta+E[p_Y\log(1/p_Y)],\qquad
 p_Y=\Pr(G^c\mid Y),
$$
by the conditional density bound in §2. This too is within the
surface budget. Tensorize directly on that branch. In each
branch, averaging the projected relative entropies to a fixed
reference dominates the corresponding mutual informations
with $Y$. The binary indicator itself costs at most its entropy
per patch. Consequently
$$
 \sum_i I(U_{A_i};Y)
 \le J\,H_{\rm bin}(\pi)+C n^3\log\beta\le C' n^3\log\beta .
$$
For every patch its far set lies in $Y$. Translation invariance
gives the same left side of (1) for each position with the full
far set. Divide by $J$ to obtain (1).

## 5. Application to predictions with a pin

Let $P$ be the remote pin and $A$ a patch of the near slice,
embedded in a four-dimensional cube as above. More generally
let $A$ be a union of $m$ such patches mutually separated by
at least $3n$ lattice spacings. Let $D$ be any set far from
all of them. The chain rule, adding earlier patches to the
far data, gives
$$
                    I(U_A;U_D)\le C m k^4\log\beta/n .         \tag{7}
$$
The same bound applies to $I(U_A;U_D\mid P)$ if the pin is
also far. This follows by including $P$ in the far data before
using the chain rule. It does not give a bound for an arbitrary
fixed value of the pin.

Take the original word $F$ and $f_t=E[F\mid P,X_t]-E[F\mid P]$
of [fixed-pin.md](fixed-pin.md). For a fixed bounded witness
$B_j$ in its approximation hypothesis, with bound $M_j$,
all of its supporting links lie in the far data for small
enough mesh. Use fixed physical collars, $\beta=O(\log(1/a))$
and a fixed physical horizon. By conditional Pinsker,
$$
 \|E[B_j\mid P,U_A]-E[B_j\mid P]\|_2^2
                 \le 2 M_j^2 I(U_A;U_D\mid P).
$$
Here and below the patch is at the near slice. Work with
complete spatial links as the separator. For gauge-invariant
words the full-slice prediction depends only on its orbit
by gauge invariance. Thus projecting $f_t$ down to $P,U_A$
gives the difference of the two corresponding predictions
of $F$, even for raw patch links.

For the error $F-B_j$ the same difference of projections has
norm at most $\|E[F-B_j\mid P,X_t]\|_2$, bounded in turn by
its reflected norm at time zero by projection along the
fixed-pin path. That norm has upper limit at most $\epsilon_j$
as in (1) of fixed-pin.md. Send the mesh to zero, then the
period to infinity, then $j\to\infty$. Whenever
$m k^4\log\beta/n\to0$, this proves
$$
                 \|E[f_t\mid P,U_A]\|_2\longrightarrow0 .      \tag{8}
$$
The bound is uniform over the indicated locations and all
times in a fixed physical window. It remains true with
additional near-slice data $D'$ far from $A$ if the left
side is replaced by the **increment**
$E[f_t\mid P,U_{D'},U_A]-E[f_t\mid P,U_{D'}]$, by including
$D'$ with the pin throughout. A decoder may use all that
side information. Data in the intervening buffer are excluded.

For a word with nonzero limiting vector, the normalization
$\|f_t\|_2$ stays bounded below on every fixed horizon in the
iterated limits. At its endpoint $T$ the mixed reading in (4)
of fixed-pin.md differs from $C(T)>0$ by at most
$\|v\|\epsilon_j$ in upper-limit absolute error, by reflection
Cauchy–Schwarz and contraction of reflected translations (or
by choosing the word on the unshifted side to be the error).
Fix $j$ large enough and apply (4) there with a vanishing pin
term. Monotonicity gives the same lower bound earlier. Thus
(8) excludes even rare-event decoders with unit second moment
on these patches as an explanation of the persistent signal.
The constants can depend on the word and horizon, as allowed
by the fixed-pin order of limits.

**What remains.** A signal encoded collectively across a
macroscopic region can pass (8). The estimate applies to
ordinary massive signals as well. It excludes a localized
mechanism for persistence, and supplies no lower bound on
the mass. In particular no independent-patch tensorization
across a fully covered slice follows from (1).

## 6. Check on a four-dimensional grid

[check_patch.py](check_patch.py) forms the free curl matrix on
$4^4$ vertices and the restricted covariances of all sixteen
disjoint $2^4$ patches. Each patch has 17 positive directions
per color. The lowest positive covariance is about 0.723197.
The norm of the stacked whitened Gram matrix is about 1.382749,
agreeing to numerical accuracy with the reciprocal lower bound
for that grid. It exceeds one, so independence would give the
wrong estimate. This is a floating-point check of the linear
algebra in (5)–(6), not a numerical proof of (1).
