# Electric scalar noise at the first precision

**Result conditional on the specified ultraviolet estimates.**
On the periodic SU(2) Wilson trajectory, the earliest observation
has vanishing predictive power on the inputs needed by the
[moving-cut argument](bridge.md). This includes the scalar channel
left open in [early.md](early.md). The result applies at fixed
physical period before passage to large volume. It allows a
superpolynomially small set of pins. It does **not** establish
the essential supremum over all pins of the cost in flow.md,
or the all-tilt quadratic inequality (2) in early.md. Neither
stronger statement is needed here.

The only external analytical input beyond Wilson reflection
positivity is a one-plaquette replication bound. Section 1 spells
out how to get it from the source estimates in
[OpenAI, *Continuum Yang–Mills theory*, 15 November, §§21–23](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf).
We use those estimates as hypotheses and have not verified the
underlying construction. Sections 2–5 give a separate probabilistic
implication for any law with the stated replication bound and
reflection and separator properties.

## 1. Obtaining a small chessboard seminorm

Write $a=a_N$ for the cutoff, $S_j=\log(1/a_j)$, $R$ for
the fixed physical period, $r=a_m/a$ for the number of sites
along the side of a reflection cell. Choose the hierarchy level
with $r=a^{-0.32+o(1)}$. This is possible because
$\log L_j=o(S_{j-1})$. Along an electric interface let
$d_e=2+2s(U_{p(e)})$ with $s$ the half trace, and write
$D_e=d_e-E d_e$ using the **unconditional** mean. Put the
anchor vertex of the plaquette at the center of a link-seam
cell, and use the replication seminorm $z$ of (23.9).
The bound needed below, for each reflected orientation, is
$$
           z(D_e)\le a^{1.056+o(1)}.                          \tag{1}
$$
The exponent matters: we need a saving beyond one power of $a$.
A separated two-point bound by itself does not give (1).

Here are the scale details for the cited source method.
Use an admitted schedule with the fixed weight-three stencil,
the support and derivative reserves of §21, the choice
$\gamma=0.30<2/5$ of §22 and the delays for §23.2.

* Use the insertion $a^{-3}(d_e-4)$ with engineering parameter
  $D_*=3$. Its encoded cutoff germ is $d_e-4$. It has zero
  jet through degree three since small plaquette curvature
  starts at degree two and the half trace has zero first
  derivative at identity. More generally the gauge invariant
  curvature coordinates through weight three contain just the
  unit: one adjoint factor, differentiated or not, admits no
  invariant linear functional for the simple Lie algebra.
  We are using the general source theorem for a smooth germ,
  not postulating a physical field of dimension three.
* The initial bound $B_*$ in Lemma 22.3 can be taken
  $e^{o(S_N)}$. The plaquette has fixed support, is bounded
  on the full group and has bounded derivatives of each
  fixed order. At the scheduled orders the constants enter
  the pre-block bounds. Keep the masked germ on the good
  stencil. The complementary term requires an actual flag
  and uses the same forced merger as (22.5) and (22.14).
  The fixed stencil and finite-list costs are absorbed by
  the delays. This checks the noncanonical initialization
  used here, including simultaneous copies. The support of
  the stencil can include the anchor and required halo.
* Match the coordinate at a fixed admitted reference level
  using Lemma 22.3. The comparison column is just a constant.
  Thus the actual difference is $a^{-3}(d_e-c_N)$ for some
  scalar $c_N$. Equation (22.6) gives the envelope
  $n_j=e^{o(S_N)}e^{-\gamma(S_N-S_j)}$ for the encoded
  discrepancy, **including** its unit. By symmetry take the
  corresponding images in reflected cells. The common
  envelope prefactor absorbs the initial stencil costs.
  The ratios $L_j^\gamma$ are precisely those discussed
  after (22.16).
* Stop the joint array at the first $\ell\ge m$ satisfying
  (23.13), with $a_m/a_\ell$ sufficiently large compared to
  $M_\ell^2$. The separation and alignment are those of
  the centered case in Lemma 23.2. The replication centers
  differ by multiples of $a_m$ and the cell orientation
  images transform the stencils. The ratios of scales are
  odd for the link seams. Here $S_\ell=S_m+o(S_m)$, so
  $\ell<N$ eventually. The fit and separation conditions
  thus hold along this moving sequence. The jointly
  initialized discrepancy markers propagate by Theorem
  22.4 down to $\ell$. The fixed reference level is used
  only for the one-source match, never for the joint stop.
* Use (22.15)–(22.16) **at that stop**, then take the
  replication root. The physical factor is $a_\ell^{-3}$,
  the inverse radius costs $n_\ell\widehat g_\ell^{-b_{\rm src}}$,
  and the terminal exponential costs
  $\exp(C_\ell(a_m/a_\ell)^4)=e^{o(S_\ell)}$ by the delays
  in the proof of (23.14). This is why simply treating the
  constant of the fixed-side (23.15) as uniform would be
  unjustified. Returning to bare units gives
  $$
  z(d_e-c_N)\le e^{o(S_N)}
       (a/a_\ell)^3 e^{-\gamma(S_N-S_\ell)}
      = a^{0.32(3+0.30)+o(1)} .
  $$
  By (23.10) with identities elsewhere, the difference
  $|E d_e-c_N|$ is bounded by the same seminorm. The
  triangle inequality gives (1).

## 2. Move the pin out of the reflection cell

Take a remote complete spatial orbit $P$ in the complement of
the time half centered on our interface. For definiteness
take the interface from time 0 to $a$, the separating pair
$Q$ at $-R/4,R/4$, and $P$ close to the antipode $R/2$.
The period and site seams are chosen as in the cited paper.
This works throughout a fixed physical stride about the
antipode when $R$ is sufficiently large. For an observable $G$
in the central half, Markov separation, Jensen and reflection
in the two seams give
$$
 E|E[G\mid P]|^2\le E|E[G\mid Q]|^2= E[G\,\theta_Q G].         \tag{2}
$$
Equivalently condition on full spatial links at the seams.
The conditional expectations of gauge-invariant observables
are invariant under independent seam gauge transformations.
No estimate on the pin density is being made.

Split spatial edges into $B=3r^3$ classes by direction and the
three anchor residues modulo $r$. At each class use a translated
cell grid centered on its anchors. Each anchor of this class lies
in a distinct cell, and the reflection about the quarter slices
puts its image at a cell center in the opposite time layer, since
$R/(2a_m)$ is integral. For powers of the same plaquette use a
single cell. Applying the chessboard inequality (23.10) to the
right side of (2), then taking square roots, yields for any
multi-index on one class
$$
 E_P\left|E\left[\prod_e D_e^{k_e}\mid P\right]\right|
     \le z_*^{\,\#\{e:k_e=1\}}
             \prod_{e:k_e\ge2}4^{k_e},\qquad
 z_*=\max_{\text{orientations}}z(D_e).                       \tag{3}
$$
We use only the supremum bound on repeated edges. The absolute
value is outside the conditional expectation. This distinction
preserves the cancellation of every singly occupied cell.

## 3. Uniform small tilts with overwhelmingly probable pins

Set $t_*=a^{0.995}$, $H=10t_*^2$, and $\eta=0.005$.
For one class put $W=B\sum_{\rm class} h_e D_e$. For every
fixed integer $k\ge1$,
$$
 E_P\sup_{|h_e|\le H} E[(\cosh W-1)^k\mid P]
                  \le C_k a^{2\eta k}.                       \tag{4}
$$
Expand the entire function with nonnegative coefficients
starting at degree $2k$. Apply the triangle inequality to
the coefficients after conditional expectation, replace
$|h_e|$ by $H$ and use (3). Enlarge each input of the
majorant by $a^{-\eta}$, gaining $a^{2\eta k}$ outside.
Coefficientwise $(\cosh w-1)^k$ is dominated by $e^{kw}$.
With $u=kBHa^{-\eta}$ and $M=O_R(a^{-3}/B)$ sites in the
class, the remaining sum is bounded by
$$
 (1+u z_*+e^{4u}-1-4u)^M\le \exp\{M(u z_*+C u^2)\}.
$$
All series converge absolutely at fixed cutoff. Supremums
are measurable by continuity. The powers of $a$ in $u,Mu z_*,
Mu^2$ are respectively $1.025,0.041,0.010$ up to $o(1)$.
Constants may depend on $k$ and the fixed period.

By conditional Jensen and (4), the probability for one class
that $\sup_h E[\cosh W-1\mid P]>a^\eta$ is at most
$C_k a^{\eta k}$. Union over the polynomial number of classes
and steps of a fixed physical stride. Taking $k$ arbitrarily
large after fixing a desired power gives a common good set of
pins with complement $O_{R,A}(a^A)$ for every $A$. The good
set is defined by the cosh test and is independent of $k$.
No ultraviolet schedule is changed when increasing $k$:
powers at repeat sites were estimated by their suprema.

On the good set, uniformly in the tilts,
$E[e^W-1-W\mid P]\le2a^\eta$ since the exponential remainder
is nonnegative and bounded by $2(\cosh W-1)$.
Consequently $\log E[e^{W-E[W\mid P]}\mid P]\le2a^\eta$
using $\log x\le x-1$. Apply conditional Hölder across the
$B$ classes with equal exponents. With $m_e(P)=E[d_e\mid P]$,
$$
 \sup_{|h_e|\le H}\log E\left[
       \exp\!\left(\sum_e h_e(d_e-m_e(P))\right)\mid P\right]
       \le 2a^\eta .                                         \tag{5}
$$
This uses a box of signed tilts. There is no division by the
tilt size. It allows a tilt chosen after seeing the pin or a
separate independent replica.

## 4. Apply the radial and angular comparisons

In [early.md §2](early.md#2-proof-of-the-radial-bound) the
quadratic moment assumption is used only for (5) there,
including the squared pair factor. At any $t\le t_*$ all
coefficients of a random copy lie in our tilt box. Each
random copy costs at most $2a^\eta$ in the exponent by (5)
here, with at most three uses. The other estimates, including
the one-sided Jensen bound on the reference overlap and the
treatment of small mixture densities, are unchanged. Thus on
good pins one may use
$$
 \delta=\exp(CVt^4+6a^\eta)-1,\qquad V=O_R(a^{-3}).
$$
The squared gain in conditional prediction from the full
observation is at most
$$
 \epsilon_a=2\sqrt\delta+12\delta+C(\exp(CVt^4)-1)
       = O_R(a^{0.0025})
$$
times the initial conditional variance. This is uniform over
all square-integrable physical inputs on the interface for
those pins. No independence among spatial plaquettes was
assumed. Without a pin the same argument gives the bound
directly, since the good set is then deterministic.

## 5. Use in the periodic near estimate

The near-stride propagation in [bridge.md §5](bridge.md#5-moving-both-cuts-avoids-the-short-arc-norm)
uses a fixed remote pin $P$ and successive conditional means
of a lattice word $F_a$. Suppose $\|F_a\|_\infty\le C_R a^{-D}$
for some finite $D$, as for a fixed finite product or bounded
physical smearing of the cutoff cylinders (22.3) with the
subpower normalization costs of Lemma 22.2. All propagated
means inherit the same bound. On the bad pins the **total**
contribution to the squared centered norm is at most
$C_R^2 a^{-2D}\Pr(P\text{ bad})=o(1)$, even after multiplication
by any fixed power of $1/a$. Conditional propagation commutes
with multiplication by a function of this unchanged pin. One
can restrict to good pins before iterating and return the
discarded contribution once. The same argument works with an
$L^{2+\nu}$ bound of polynomial growth for any fixed $\nu>0$.

In the notation of [flow.md](flow.md) the comparison on that
restricted space therefore gives
$$
       d(0,s_*)\le-\log(1-\epsilon_a)=o(1),\qquad
                  s_*=a^{0.995}/\beta .
$$
This covers $s=a$ at logarithmic running and leaves a little
extra range. The rest of the path would suffice if, for example,
on a fixed fraction of the steps the remaining adaptive cost
on the same restricted space obeyed
$$
                  \int_{s_*}^1 C(s)\,ds
                       \le \log(1/a)+O(1) .                  \tag{6}
$$
The constants in the resulting physical contraction must
survive the volume limit. The available log interval has length
$0.995\log(1/a)+\log\beta$. Integrated control with the correct
additive constant is the relevant goal. No bound of type (6)
has been proved here. The other open issue is the relative
far-cut recovery condition (9) of bridge.md. This note does not
establish a mass gap.
