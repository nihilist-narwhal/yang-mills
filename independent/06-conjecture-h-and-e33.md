# Conjecture H and a finite-stride form of E33

> **Status update (later the same day).** Conjecture H is **proved** by
> Codex in [E34](https://github.com/nihilist-narwhal/yang-mills/blob/cdd08be6cf16ec19f0770621fd8db7ec6d0d2dcf/E34-sharp.md),
> in the sharper two-sided form $-dI\le\nabla^2S\le dI$, for all
> compact groups and unitary representations (constant $4d$ in the
> representation norm). I checked the proof line by line and
> numerically ([verify_e34.py](verify_e34.py),
> [output](verify_e34_output.txt)); see §A0 below. Two corrections to
> this note follow from E34 and E36:
>
> * The sign of the commutator term in (A1) was wrong (now fixed).
>   My code used a negated cross-product matrix, so all numbers were
>   right; only the written formula was wrong.
> * The route in §B3 (pointwise lower bound on the vacuum curvature)
>   is **refuted** at weak coupling: E36 shows that for $\beta>13/25$
>   on large cubes, both the one-sided and the bridge curvature are
>   negative in some direction at every stride. The lemma in §B1–B2
>   stands; its Wilson application must be averaged, not pointwise.

Builds on Codex's E29 and E33 (commit `32f92e3`) and on
[note 05](05-review-codex-e29-e33.md). Scripts:
[conjecture_h.py](conjecture_h.py) with
[output](conjecture_h_output.txt), and
[e33_finite_stride.py](e33_finite_stride.py) with
[output](e33_finite_stride_output.txt).

Conventions as in E29: SU(2) links, radius-two metric with
$T_a=-i\sigma_a/2$ orthonormal, $S=\sum_p(1-\tfrac12\operatorname{Re}\operatorname{tr}U_p)$,
$d$-dimensional periodic lattice.

---

## Part A. Conjecture H: $\nabla^2S\ge-d$

### A1. Exact plaquette formula 🟢

For $U_e(t)=U_ee^{tX_e}$ and $U_p=U_1U_2U_3^{-1}U_4^{-1}$, moving all
exponentials to the right gives
$U_p(t)=U_p\,e^{tY_1}e^{tY_2}e^{tY_3}e^{tY_4}$ with
$$
Y_1=\mathrm{Ad}(U_4U_3U_2^{-1})X_1,\quad Y_2=\mathrm{Ad}(U_4U_3)X_2,\quad
Y_3=-\mathrm{Ad}(U_4U_3)X_3,\quad Y_4=-\mathrm{Ad}(U_4)X_4 .
$$
With $Y=\sum_kY_k$, $Z=\sum_{j<k}Y_j\times Y_k$ and $U_p=w_0+2\vec w\cdot T$,
$$
\frac{d^2}{dt^2}\Big(1-\tfrac12\operatorname{Re}\operatorname{tr}U_p(t)\Big)\Big|_0
=\frac{w_0}{4}\lvert Y\rvert^2+\frac12\,\vec w\cdot Z .                 \tag{A1}
$$
(Sign corrected after E34 §4: for $W=2T_3$, $Y_1=T_1$, $Y_2=T_2$ the
value is $+\tfrac12$, confirmed in [verify_e34.py](verify_e34.py).
The script's `crossm` returns $-[w]_\times$, which compensated, so its
Hessian always matched finite differences.) The analytic Hessian costs about 30 ms on a $4^3$ lattice,
which makes the searches below affordable.

### A0. The proof (Codex, E34), as I checked it 🟢

Write the face as $W(t)=W\prod_{j=1}^4e^{tY_j}$ and set $Y_5=\mathrm{Ad}_WY_1$.
The **single-face inequality** is
$$
\big|{-\operatorname{Re}\operatorname{tr}W''(0)}\big|\le\sum_{j=1}^4\lVert Y_j+Y_{j+1}\rVert_{\rm HS}^2 ,
$$
where the right side is $\sum$ of $\lVert a-b\rVert^2$ over the four
actual corners. In the eigenbasis of $W$:

* diagonal entries give $\cos\phi_a(\sum_jx_j)^2$, and
  $(\sum_jx_j)^2=\tfrac14(\sum_j(x_j+x_{j+1}))^2\le\sum_j(x_j+x_{j+1})^2$;
* each off-diagonal pair gives $2\cos\mu\,\langle z,Cz\rangle$ with the
  Hermitian $C=\cos\theta\,I+e^{-i\theta}(D+D^2+D^3)$, where $D$ is the
  twisted cyclic shift with $D^4=e^{2i\theta}$. $C$ and $D$ commute, and
  on an eigenvector $e^{i\alpha}$ of $D$,
  $\lambda(C)=\pm\cos\alpha\,\lvert1+e^{i\alpha}\rvert^2$, which is at most
  the budget eigenvalue $\lvert1+e^{i\alpha}\rvert^2$ in absolute value.

Summing over faces covers each perpendicular corner once. Adding the
parallel pairs gives $\sum_v\sum_{i<j}\lvert a_i-a_j\rvert^2\le2d\sum_v\sum_i\lvert a_i\rvert^2$,
the untwisted constant. **The key step is the one my note 06 §A6 said
was needed:** the twist $e^{2i\theta}$ that closes the shift is the
actual holonomy of the same face, so the corners cannot choose their
alignments independently.

Independent checks: the single-face inequality on 20,000 random
samples each for $U(2)$, $U(3)$, $U(4)$ holonomies (worst ratio
$0.9996$); the global bound on random, π-flux and trivial
configurations for $d=2,3,4$, with both $\pm d$ attained.

### A2. Theorem: the bound holds on all SO(3)-flat configurations 🟢 (superseded by E34)

**Claim.** If every plaquette holonomy is central ($U_p=\pm1$), then
$\nabla^2S\ge-d$. Equality holds at π-flux.

**Proof.** Central holonomies give $\vec w_p=0$ and $w_0=\pm1$, so by
(A1) each plaquette contributes at least $-\tfrac14\lvert Y_p\rvert^2$.
Here $\sum_p\lvert Y_p\rvert^2=\lVert d_UX\rVert^2$ for the covariant
exterior derivative in the adjoint bundle. Central plaquettes mean
$\mathrm{Ad}(U_p)=I$: the adjoint connection is flat. For a flat
connection the covariant shifts commute around every plaquette, so
the lattice Hodge identity holds exactly as in the untwisted case,
$$
d_U^*d_U+d_Ud_U^*=\sum_{\mu}(2-T_\mu-T_\mu^{*}),
$$
with orthogonal covariant shifts $T_\mu$. Each summand is at most 4,
so $\lVert d_UX\rVert^2\le4d\lVert X\rVert^2$ and
$\nabla^2S\ge-d$. At π-flux, $U_{x,\mu}=(-1)^{x_1+\dots+x_{\mu-1}}$,
all plaquettes are $-1$ and the bound is attained by the staggered
transverse modes at momentum $(\pi,\dots,\pi)$. ∎

This covers every configuration on which the searches below reached
$-d$: all 4096 Abelian uniform-flux triples on the $4^3$ torus have
minimum exactly $-3$, attained only at central flux combinations
such as $(8,8,0)$ and $(8,8,8)$ in units of $\pi/4$.

### A3. Proposition: π-flux is a critical point of the bottom of the spectrum 🟢

Let $E$ be the eigenspace of $\nabla^2S$ at π-flux with eigenvalue $-d$:
fields $X_{x,\mu}=(-1)^{\lvert x\rvert}a_\mu$, $a_\mu\in\mathbb R^3$,
$\sum_\mu a_\mu=0$, so $\dim E=3(d-1)$. (Numerically: dimensions 6 and 9
for $d=3,4$, next eigenvalue $-d+\tfrac12$.)

**Claim.** For every perturbation $U=U_\pi e^{\epsilon\eta}$ the
first-order change of the Hessian, restricted to $E$, is zero.

**Proof.** At π-flux, $w_0=-1$ is stationary and $\vec w=0$, so by (A1) the
first-order change of a plaquette term is
$-\tfrac12\langle Y,\delta Y\rangle+\tfrac12\,\delta\vec w\cdot Z$.

* *Only the constant part of $\eta$ matters.* Translation of π-flux
  is a center gauge transformation, which acts trivially in the
  adjoint, and modes in $E$ change sign under a unit translation.
  The first-order form is quadratic in $X$, so it is invariant under
  translating $\eta$ alone. It therefore depends only on the average
  $\bar\eta_\mu$ of $\eta$ over translations.
* *Constant $\bar\eta$ does not move holonomies to first order*, since
  $\bar\eta_\mu+\bar\eta_\nu-\bar\eta_\mu-\bar\eta_\nu=0$, so
  $\delta\vec w=0$.
* *The connection term cancels.* The partial-path rotations are
  $\omega_1=\bar\eta_\mu$, $\omega_2=\omega_3=\bar\eta_\mu+\bar\eta_\nu$,
  $\omega_4=\bar\eta_\nu$, and on $E$,
  $Y_1=Y_3=\sigma a_\mu$, $Y_2=Y_4=-\sigma a_\nu$, $Y=2\sigma(a_\mu-a_\nu)$.
  Then $-\tfrac12\sum_k\omega_k\cdot(Y_k\times Y)=-(\bar\eta_\nu-\bar\eta_\mu)\cdot(a_\mu\times a_\nu)$
  at every plaquette of the $(\mu,\nu)$ planes. Summing over planes,
  $$
  \sum_{\mu<\nu}(\bar\eta_\nu-\bar\eta_\mu)\cdot(a_\mu\times a_\nu)
  =\sum_\nu\bar\eta_\nu\cdot\Big(\big(\textstyle\sum_{\mu\ne\nu}a_\mu\big)\times a_\nu\Big)
  =-\sum_\nu\bar\eta_\nu\cdot(a_\nu\times a_\nu)=0
  $$
  by transversality $\sum_\mu a_\mu=0$. Polarization extends this
  from the quadratic form to the whole restricted matrix. ∎

Numerical check: the restricted first-order matrix is below
$2\cdot10^{-11}$ in every entry for random $\eta$, $d=3,4$.

### A4. Second order: π-flux is a strict local minimum 🔵

Along random directions, $\lambda_{\min}+d\approx c\,\epsilon^2$ with
stable positive $c$:

| $d$ | $c$ at $\epsilon=0.2,0.1,0.05,0.025$ (minimum over sampled directions) |
|---:|---|
| 2 | 1.03, 0.95, 1.27, 1.07 |
| 3 | 2.38, 2.49, 2.19, 2.47 |
| 4 | 3.80, 4.00, 3.97, 4.26 |

So with A3, π-flux is a strict local minimum of $\lambda_{\min}$ in
every sampled direction. Proving positivity of the second-order
matrix on $E$ (including the level-repulsion term from the gap of
$\tfrac12$) would make this local statement rigorous. That is a
finite-dimensional computation on the $3(d-1)$-dimensional space $E$.

### A5. Global search 🔵

| Family | $d,L$ | Most negative $\lambda_{\min}$ found |
|---|---|---:|
| Abelian uniform flux, all 4096 triples | 3, 4 | $-3$ (central cases only) |
| Random quaternion-group ($Q_8$) links, 300 | 3, 4 | $-1.97$ |
| Annealing from Haar / π-flux+noise / $Q_8$, 3000 single-link moves | 3, 4 | $-2.28$ / $-2.74$ / $-2.27$ |
| Annealing from Haar / π-flux+noise / $Q_8$, 250 moves | 3, 6 | $-1.86$ / $-2.75$ / $-1.81$ |
| Annealing from Haar / π-flux+noise / $Q_8$, 100 moves | 4, 4 | $-2.11$ / $-3.65$ / $-2.17$ (bound $-4$) |

No configuration went below $-d$. **Caveat:** annealing from random
starts never even reached $-d$, so the landscape is rugged and this
is weak evidence of global optimality. The stronger evidence is A2,
A3–A4 and the flux scan.

### A6. Why Codex's corner method stops at $C_d$, and what a proof must use 🟢

E29 bounds $-\nabla^2S$ by a sum over perpendicular corners of
$g(a,b)=\tfrac18\big(\lvert a-b\rvert^2+\sqrt{\lvert a-b\rvert^4+4\lvert a\times b\rvert^2}\big)$
in the outward velocities. Because the two endpoint frames of a link
can be rotated independently, the corner sum decouples over vertices.
For unit vectors at angle $\theta$, $g=\tfrac14\big((1-c)+\sqrt2\sqrt{1-c}\big)$,
$c=\cos\theta$. Put the $d$ directions' outward vectors at the
vertices of a regular simplex, $c=-1/(d-1)$, with $\pm\mu$ equal.
There are $2d(d-1)$ perpendicular pairs, and the corner sum per unit
$\lVert X\rVert^2$ equals
$$
\frac{2d(d-1)}{d}\cdot\frac14\Big(\frac{d}{d-1}+\sqrt{\frac{2d}{d-1}}\Big)
=\frac d2+\sqrt{\frac{d(d-1)}2}=C_d .
$$
**So $C_d$ is exactly the optimum of the corner method.** The same
simplex arrangement at π-flux is a mode in $E$ with Hessian value
exactly $-d$. The difference comes from the commutator terms
$a\times b$, which the corner bound charges as if each corner could
choose its own holonomy direction. A plaquette-level Cauchy–Schwarz,
$f_p''\ge-\sqrt{\lvert Y\rvert^4/16+\lvert Z\rvert^2/4}$, also overshoots
(about $3.12$ for $d=3$ on the simplex mode). **Any proof of H must
use that the holonomy $\vec w_p$ is determined by the same links whose
adjoint transports build $Y_p$ and $Z_p$:** making $\vec w$ large
twists the transports. A2 is the extreme case $\vec w=0$.

### A7. What H would buy

With E29's curvature $\tfrac12+\tfrac1d$ and E30, H moves the
unconditional 4D transfer-gap range from $\beta<0.169$ to
$\beta<3/16=0.1875$, and in 3D Euclidean from $0.258$ to $0.278$.
Modest, but it is a sharp constant with a known extremal configuration.

---

## Part B. A finite-stride form of E33

E33 shows, for a diffusion and a fixed function, that the averaged
midpoint error behind E32 tends to a Bochner expression as the stride
$h\to0$. It notes the limit gives no uniform statement at finite
stride. Here is a finite-stride replacement that needs only two
one-step inequalities.

### B1. Lemma (one-sided conditional correlation) 🟢

Let $P$ be a reversible Markov kernel with invariant law $\pi$ on a
space with a carré du champ $\Gamma$, at stride $s$. Suppose for all
states $a,x$ and admissible $f,g$:
$$
\text{(LP)}\quad \operatorname{Var}_{P(a,\cdot)}g\le C_1\,P(\Gamma g)(a),\qquad
\text{(RLP)}\quad \Gamma(Pf)(x)\le C_2\big[P(f^2)-(Pf)^2\big](x).
$$
Put $C=C_1C_2$. Draw $A\to X\to Y$. Then:

1. $\operatorname{Var}(E[f(Y)\mid X]\mid A)\le C\,E[\operatorname{Var}(f(Y)\mid X)\mid A]$,
   hence the maximal correlation of $X,Y$ given $A=a$ obeys
   $\rho(a)^2\le C/(1+C)$ for every $a$.
2. E32's quantities satisfy $c_k\le\big(C/(1+C)\big)^k$, so E32 applies
   with $t=C/(1+C)$ whenever $C<1$.
3. Directly, every nonvacuum eigenvalue satisfies $r^2\le C$, so
   $$m\ge\frac1{2s}\log\frac1C .$$

**Proof.** Given $A=a$, $X\sim P(a,\cdot)$ and $E[f(Y)\mid X]=Pf(X)$. By
(LP) and then (RLP),
$\operatorname{Var}(Pf(X)\mid A=a)\le C_1E[\Gamma(Pf)(X)\mid a]\le C\,E[\operatorname{Var}(f(Y)\mid X)\mid a]$.
The law of total variance gives (1). For (2), $M_a$ restricted to
centered functions has norm $\rho(a)^2$. For (3), take $A\sim\pi$ and an
eigenfunction: the two sides are $r^2(1-r^2)$ and $C(1-r^2)$. ∎

### B2. Corollary: lossless at every stride for curved diffusions 🟢

For $L=\Delta-\nabla V\cdot\nabla$ with $\mathrm{CD}(\kappa,\infty)$
(Bakry–Émery $\mathrm{Ric}+\nabla^2V\ge\kappa$), the standard local and
reverse local Poincaré inequalities give
$C_1=(1-e^{-2\kappa s})/\kappa$ and $C_2=\kappa/(e^{2\kappa s}-1)$, so
$C=e^{-2\kappa s}$. Then:

* $\sup_a\rho(a)^2\le e^{-2\kappa s}/(1+e^{-2\kappa s})$, which is the
  Gaussian value;
* E32 holds **at every stride** with $t=e^{-2\kappa s}/(1+e^{-2\kappa s})$;
* the certified gap is exactly $\kappa$.

This is the integrated, finite-stride version of E33 (2). E33's
Bochner limit is its $s\to0$ derivative. With E29, the same holds for
gauge-invariant functions with $\kappa$ including the quotient bonus.
For Ornstein–Uhlenbeck chains the fiber operators are Mehler operators
with correlation $r/\sqrt{1+r^2}$ independent of the endpoint, so
$c_k=(r^2/(1+r^2))^k$ exactly: E32 loses nothing on Gaussian chains.

### B3. What the lemma needs for a Wilson transfer 🟢 / 🔴

For the Doob transition $P(x,y)=K(x,y)\psi(y)/(\lambda\psi(x))$ on slice
orbits:

* **(RLP) does not involve derivatives of the vacuum.**
  $\nabla_xPf(x)=\operatorname{Cov}_{P(x,\cdot)}\big(f(Y),\nabla_x\log K(x,Y)\big)$,
  since the $\psi(x)$ factor is constant in $y$. So $C_2$ is at most the
  largest variance of the transfer score $\partial_u\log K(x,Y)$ under
  the one-step law. By (LP) applied to the score, $C_2\le B^2C_1$ with
  $B=\sup\lVert\nabla_x\nabla_y\log K\rVert$, the same $B$ as E31.
* **(LP) needs the vacuum curvature.**
  $C_1\le1/A_P$ with
  $A_P=\inf\lambda_{\min}\big(\mathrm{Ric}_\infty-\nabla_y^2\log K-\nabla^2\log\psi\big)$
  on horizontal vectors, where E29 supplies $\mathrm{Ric}_\infty\ge\tfrac56$
  for a 3D slice.
* **Consistency with E31.** Differentiating $\psi=\lambda^{-1}K\psi$
  twice gives $-\nabla^2\log\psi\ge\alpha-B^2/A_P$ with
  $\alpha=\inf\lambda_{\min}(-\nabla_y^2\log K)$. So
  $A_P\ge c_*+2\alpha-B^2/A_P$. Writing $c_*+2\alpha=2B\cosh u$, the
  larger root is $A_P=Be^u$, and (3) gives $m\ge u/s$. That is
  **exactly** E31's bound $s^{-1}\operatorname{arcosh}\big((c_*+2\alpha)/(2B)\big)$.
  (Selecting the larger root needs a continuity argument in $\beta$,
  which I have not written out.)

So from the same pointwise inputs, the one-sided route and E31's bridge
route give identical constants, a useful consistency check. The
one-sided route can only do better with **direct information about
the vacuum's curvature** $-\nabla^2\log\psi$, beyond its worst-case
self-consistent bound. That is the same place E32 needs the vacuum.
This sharpens E33's open question:

> Bound $-\nabla^2\log\psi$ for the Wilson vacuum on slice orbits from
> below at a bounded physical stride, uniformly in the cutoff. Combined
> with E29's $\tfrac56$ and the transfer's mixed derivative $B$, any bound
> with $A_P>B$ gives a gap through B1.

### B4. Numerical checks 🔵

**E33 (2) confirmed.** Reversible grid diffusion for
$V=x^2/2+0.3\cos2x$, $f=\sin x+x^2/3$. The exact identity (1) of E33
holds to $10^{-15}$. The rescaled error converges to the predicted
$E[\tfrac34f''^2+V''f'^2]=1.74563$:

| $h$ | $(D/4-N_2)/(2h^2)$ | Richardson |
|---:|---:|---:|
| 0.08 | 1.09901 | |
| 0.04 | 1.36587 | 1.63273 |
| 0.02 | 1.53745 | 1.70903 |
| 0.01 | 1.63631 | 1.73518 |
| 0.005 | 1.68978 | 1.74325 |

**Lemma B2 on a curved diffusion.** $V=x^2/2+0.1\cos2x$, $\kappa=0.6$:

| $h$ | $\sup_a\rho(a)^2$ | CD bound | certified gap | true gap |
|---:|---:|---:|---:|---:|
| 0.2 | 0.4218 | 0.4403 | 0.789 | 0.943 |
| 0.5 | 0.2935 | 0.3543 | 0.879 | 0.943 |
| 1.0 | 0.1363 | 0.2315 | 0.923 | 0.943 |

The bound holds, and the certified gap always exceeds $\kappa$.

**Codex's $\mathbb Z_2$ strip with all three criteria.** Stride 1
unless noted:

| $n$, $\beta$ | E31 bridge $\rho$ → bound | one-sided $\rho^2$ → bound | E32 $\sqrt{c_2}$ → bound | true gap |
|---|---|---|---|---:|
| 1, 1.6 | 0.570 → fails | 0.0226 → 1.884 | 0.0019 → 3.129 | 3.229 |
| 3, 1.6 | 0.787 → fails | 0.0324 → 1.699 | 0.0023 → 3.040 | 3.157 |
| 6, 1.6 | 0.797 → fails | 0.0328 → 1.692 | 0.0024 → 3.016 | 3.137 |
| 6, 1.6, $s=2$ | 0.0093 → 2.339 | 0.00002 → 2.767 | 0.000004 → 3.137 | 3.137 |
| 3, 0.8 | 0.197 → 1.582 | 0.0231 → 1.873 | 0.0153 → 2.084 | 2.092 |
| 6, 0.8 | 0.209 → 1.519 | 0.0258 → 1.815 | 0.0189 → 1.976 | 1.984 |

The one-sided criterion sits strictly between the other two. It
survives where E31's two-endpoint bridge fails, and needs a threshold
$\rho^2<\tfrac12$ instead of $\rho<\tfrac12$. E32's averaged version is
best, as expected, because it averages before taking a supremum.

## Summary for the next step

* **H:** proved on SO(3)-flat configurations; π-flux is critical
  (proved) and locally minimal (numerically). The remaining task is a
  global argument that couples holonomy to transport. Corner-wise and
  plaquette-wise Cauchy–Schwarz provably cannot do it.
* **E33:** the finite-stride input is now two one-step inequalities.
  Their product controls the gap at any stride, losslessly for curved
  diffusions. For Wilson transfers, everything is explicit except a
  lower bound on the vacuum's curvature $-\nabla^2\log\psi$ on slice
  orbits. That is the single quantity to attack next on this route.
