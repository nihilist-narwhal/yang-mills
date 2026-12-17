# Nested reflection cells reach the angular threshold

**Improvement of [scalar.md](scalar.md).** Under the same
ultraviolet source estimates, for every fixed $0<\epsilon<1/4$
we can take
$$
                t_*=a^{3/4+\epsilon}
$$
in the good-pin conclusion, instead of $a^{0.995}$.
This reaches every fixed power strictly inside the range
$Vt^4=o(1)$ for $V$ of order $a^{-3}$. It makes no claim at
the endpoint. The [common-sign example](early.md#4-two-checks-on-the-power-of-t)
shows why the angular bound alone cannot do better for general
invariant laws.

We control *all signed tilts at once* using a generating function
of seminorms. A single occupied cell receives its full
one-plaquette saving. Multi-occupation splits into a contribution
already counted in a child and one paid for by at least two
children. This avoids one expensive application of Hölder across
all spatial residues at a large separation.

## 1. A finite nested family

Keep $R$ fixed and let $\delta=1/(2J)<\epsilon/4$ with $J$
a fixed integer. Choose hierarchy sides in lattice units
$$
              r_j=a^{-\alpha_j+o(1)},\qquad
              \alpha_j=j\delta,\quad 1\le j\le J .
$$
Ratios of consecutive sides are odd integers, tending to infinity.
They give nested link-seam tilings. Use time center zero at
all levels. Fix a small relative interior margin, say $1/10$.
For any plaquette anchored with that margin, in any of its
reflected orientations, the one-plaquette bound we use is
$$
                    z_j(D_e)\le a^{3\alpha_j}.                \tag{1}
$$
Here $z_j$ is the replication seminorm for the given position
within that cell. Indeed §1 of scalar.md with $0.32$ replaced
by $\alpha_j$ gives $a^{3.3\alpha_j+o(1)}$ at the center.
The joint stop still precedes the cutoff by a fixed positive
fraction in log scale. For interior translates apply the
bracketing argument of (23.11)–(23.14) of the source paper:
subdivide using the largest hierarchy side below the margin
times $r_j/16$, put the stencil at surrounding smaller-cell
centers, and use log convexity along lattice translations in
each direction. The smaller side has the same log exponent
by $\log L_m=o(S_{m-1})$. The reflected arrays of those
bracketing copies are on smaller-cell centers. With identity
in unused cells, (23.10) bounds the larger root by the smaller
one. All stencils fit eventually. Only finitely many $j$ and
orientation images occur, so the slack yields (1).

We can partition edges into $B=O_{J,R}(\log(1/a))$ classes,
each with its own nested tiling, so every anchor lies in the
interior at **every** level. To see this, shift the top spatial
center uniformly by an integer vector modulo its side. For
each prescribed anchor in each coordinate, first restrict the
residue modulo $r_1$ to the central half of its interval.
At the next level, conditional on the lower residue, the
higher digit is uniform among $r_{j+1}/r_j$ choices. At least
a third of choices land in the central half for small $a$.
The probability of success through all levels and coordinates
is bounded below by a positive constant depending only on $J$.
Independent shifts and the union bound cover the $O_R(a^{-3})$
anchors. Fix a successful cover and assign each edge to one
successful shift. There is no gauge randomness in this choice.
The constants here can be large as $\epsilon$ decreases.

## 2. The nested inequality

For a cell $C$ at level $j>1$ take factors $F_i$ supported
strictly inside respective children $C_i$. Then
$$
           z_C\!\left(\prod_i F_i\right)
                         \le \prod_i z_{C_i}(F_i).             \tag{2}
$$
Replicate the entire parent product on the torus. Parent
reflections map children to children, with their local factors
transported by reflections and translations. Apply (23.10) on
the child tiling to all factors, filling blanks by identities.
Taking the parent replication root cancels the multiplicity of
each child position. The seminorm is unchanged by transporting a
cell and its contents together. This follows by reflecting or
translating the full replicated array, with complex conjugation
when necessary. All factors used below are real.

Use just the cells meeting the anchor layer, one temporal child
per spatial child at each step, with the others empty. Let $n_C$
count the edges of a fixed class assigned to $C$, so
$n_C\le3 r_j^3$. For $u>0$ define
$$
 Z_C(u)=\sum_{\mathbf k\ge0} z_C\left(\prod_{e\in C}D_e^{k_e}\right)
              \prod_{e\in C}\frac{u^{k_e}}{k_e!}
       =1+L_C+Q_C .
$$
The sum uses only the assigned edges. $L_C$ is its degree-one
part and $Q_C$ is the sum of all higher degrees. We have
$L_C\le n_C u a^{3\alpha_j}$. At level one use the supremum
bound to get $Q_C\le e^{4n_C u}-1-4n_C u$. At higher levels,
with $A_C=\sum_i (L_{C_i}+Q_{C_i})$, we have
$$
                 Q_C\le \sum_i Q_{C_i}+e^{A_C}-1-A_C.         \tag{3}
$$
Indeed a monomial with exactly one nonempty child and total
degree at least two costs at most that child's higher-degree
bound by (2). For at least two nonempty children the product
expansion and (2) give the second term, since the elementary
symmetric sums of nonnegative numbers are bounded by the
corresponding exponential coefficients. The linear part is
estimated afresh at the parent scale. Using the product bound
on the linear part too would lose this improvement.

## 3. Exponent bookkeeping

Set $H=10t_*^2$, $\eta=\epsilon/2$ and
$u=kBHa^{-\eta}=a^{3/2+3\epsilon/2+o(1)}$ for any fixed
positive integer $k$. Uniformly through the finite hierarchy,
$$
                 Q_C\le C_j n_C u^2 a^{-4\delta}.             \tag{4}
$$
At level one $n_Cu=o(1)$ and $n_C=O(a^{-3\delta+o(1)})$.
Given (4) on the children,
$$
 A_C\le n_C(u a^{3\alpha_{j-1}}+C_{j-1}u^2 a^{-4\delta})=o(1)
$$
since $\alpha_j-\alpha_{j-1}=\delta$ and $\alpha_j\le1/2$.
Thus the cross term in (3) is $O(A_C^2)$. After division by
$n_C u^2 a^{-4\delta}$ for a nonempty cell, it costs at most a
constant times
$$
 n_C a^{6\alpha_{j-1}+4\delta}
       + n_C u^2 a^{-4\delta}=o(1).
$$
Indeed the first exponent is at least
$3\alpha_j-2\delta+o(1)$, and the second at least
$3/2+3\epsilon-4\delta+o(1)$. Summing the inherited terms
uses $\sum_i n_{C_i}=n_C$. This proves (4) with constants
depending on the fixed number of scales.

At the top, $\sum_C n_C\le O_R(a^{-3})$. Therefore
$$
 \prod_{C\text{ top}} Z_C(u)
 \le\exp\{O_R(a^{-3})(u a^{3/2}+C_J u^2 a^{-4\delta})\}
 =1+o(1).                                                     \tag{5}
$$
The two powers in the exponent are $3\epsilon/2+o(1)$ and
$3\epsilon-4\delta+o(1)$.

## 4. Remote pins and consequence for near contraction

For each monomial in one class, (2) of scalar.md and the
top-scale chessboard inequality give
$$
 E_P\left|E\left[\prod_e D_e^{k_e}\mid P\right]\right|
       \le\prod_{C\text{ top}} z_C\left(\prod_{e\in C}D_e^{k_e}\right).
$$
The reflected layer is exactly $R/2$ away in anchor time
and reflection preserves the top tiling. Its occupied cells
are disjoint from the original layer and give identical factors
before taking the square root. With $W=B\sum_{\rm class} h_e D_e$,
the expanded majorant for
$E_P\sup_{|h_e|\le H} E[(\cosh W-1)^k\mid P]$ is now
$a^{2\eta k}\prod_{C\text{ top}}Z_C(u)$ by the coefficient
argument of scalar.md §3. Equation (5) is sufficient for the
same good-pin conclusion. The argument does not require a
chessboard estimate for a conditionally tilted gauge law.

Consequently the incoming squared prediction fraction at
$s_*=a^{3/4+\epsilon}/\beta$ is
$O_R((Vt_*^4+a^\eta)^{1/2})=O_R(a^{\epsilon/4})$ on the
good pins. Discard the exceptional contribution once as in
scalar.md §5. For example, taking $\epsilon=0.01$ allows
unscaled precision $a^{0.76}$ instead of $a\beta$.

What remains is the integrated rate for $s\ge s_*$. This
interval has log length
$(3/4+\epsilon)\log(1/a)+\log\beta$. The allowed total
cost is $\log(1/a)+O(1)$ with physical control of the constant.
Thus any strictly sub-$4/3$ bound on the limiting **average**
of $sC(s)$ in $d\log s$ would suffice for near contraction
if valid for some sufficiently small fixed $\epsilon$ with
the corresponding strict margin. More precisely the average
must then be below $1/(3/4+\epsilon)$ by a fixed amount.
An endpoint estimate needs the additive terms too.

This is a diagnostic, not a prediction that the average is
strictly smaller. For example a one-step stationary mode of
physical energy $m\in(0,\infty)$ has total single-input cost
$-\log(1-e^{-am})=\log(1/a)-\log m+o(1)$. If its early cost
vanishes, a strictly smaller asymptotic coefficient for the
remaining adaptive cost would contradict that finite energy.
A sharp estimate with bounded additive excess is the relevant
target. Neither that estimate nor the separate far recovery
bound has been obtained.

## Reproduction

Run `python3 -B -W error check_scalar.py`. It uses a
reflection-positive two-state ring with a biased transfer
matrix as an exact algebra check. On 36 sites the script
enumerates all 19,683 choices of powers 0, 1 or 2 in one
nine-site parent, verifies the three-child and absolute
pin bounds by integer matrix products, and checks rational
exponents in both proofs. This verifies finite identities and
bookkeeping only. The ultraviolet input is analytical.
