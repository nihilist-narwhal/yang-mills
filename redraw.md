# Whole-box updates remove the starting estimate

[Map](proof-map.md) · [Original box test](boxes.md) · [Checks](check_redraw.py) · [Color test](anchor.md)

The earlier iteration required control of resampling variance
relative to a link gradient at the first physical size. **That
input can be eliminated.** Use the resampling variance itself as
the energy. The proof needs two predictors on separated slices
and locality of the Gibbs law. There is no weak-coupling expansion.

* 🟢 The finite argument below works for the Wilson plaquette
  action of any compact gauge group at finite coupling.
* 🟡 Under the [fixed-pin hypotheses](fixed-pin.md#1-setup-and-hypotheses)
  a zero physical gap forces a large end overlap at some member
  of a **finite list** of shapes and physical sizes.
* 🔴 Controlling the actual end overlaps remains open. Existence
  and identification of the quantum theory are separate.

## 1. Replace the generator

Use lattice units. Fix one raw spatial pin. Average the pin after
all conditional operations. For a cube of side $b$ centered at
$y$, take all free links with midpoints inside. Set
$$
 P_y u=E[u\mid\text{outside the cube, pin}],\quad
 D_y=I-P_y,\quad d\nu_b(y)=dy/b^4,\quad L_b=\int D_y\,d\nu_b(y).
$$
Centers range continuously over the periodic torus, with null
ties immaterial. There are only finitely many different link
sets. $D_y$ is an orthogonal projection and
$$
              G_b(u)=\langle u,L_b u\rangle=V_b(u)
$$
in [the earlier notation](boxes.md#1-finite-statement). The kernel
consists of pin functions. Indeed strict positivity gives equivalence
with product Haar at each cutoff, and a kernel function is
independent of every free coordinate separately since it is
measurable outside each of a finite covering of cubes. Gauge
symmetries commute with these conditional projections in the full
law, including transformations of the pin.

If some periodic coordinate distance between $y,z$ exceeds $b+1$,
the cubes share neither links nor a plaquette involving both.
Conditional on the rest, the two interiors are independent. Thus
$P_y,P_z$ commute and
$\langle D_y v,D_z v\rangle=\|D_yD_zv\|^2\ge0$.
The remaining neighbors at any fixed center have $\nu_b$-measure
at most $J_b=16(1+1/b)^4$. Only these pairs can cost anything
in the two estimates below.

## 2. Two almost identical predictions force low block spectrum

Suppose $f$ and $f'$ are measurable on the pin together with
one time slice each. The two slices are more than $b$ apart
around the circle. Let $\|f\|=1$, $E[f\mid\text{raw pin}]=0$,
$\|f-f'\|\le\delta$. Split $L_b=A+B$ by putting the cubes missing
the first slice in $A$ and the rest in $B$. Then $Af=Bf'=0$.

For any $v$, expanding $\|L_b v\|^2$ gives
$$
 \|Bv\|^2\le \|L_b v\|^2+J_b G_b(v).
$$
The negative part of twice the cross term is bounded by integrating
$\|D_yv\|^2+\|D_zv\|^2$ over neighboring pairs with $y$ in $A$
and $z$ in $B$. Each center is counted in one class only.
Consequently
$$
 |\langle f,L_b v\rangle|
 =|\langle f-f',Bv\rangle|
 \le\delta\sqrt{\|L_bv\|^2+J_b G_b(v)} .
$$
Take $v=L_b^{-1}1_{(\tau,\infty)}(L_b)f$ for any $\tau>0$.
For $u=1_{(0,\tau]}(L_b)f$ we obtain
$$
 \|u-f\|^2\le\delta^2(1+J_b/\tau),\qquad
 \|L_bu\|^2\le\tau G_b(u).                                     \tag{1}
$$
This is the step where summing the prediction errors over all
boxes individually would have lost the volume. At each fixed
$\tau$ a sufficiently persistent pair gives $G_b(u)>0$.

## 3. The cost of localizing a whole-box update

Put $R=Nb$, $N>1$, $s=1-1/N$, with $R$ less than half each period.
For this calculation take $b\ge 2$. Let $w_z(y)$ equal the product
of four first Dirichlet cosines, each of amplitude $\sqrt 2$,
centered at $z$ on the cube of side $R-b$, extended by zero.
Thus a contributing small cube lies inside the large one. With
$d\nu_R(z)=dz/R^4$ we have
$$
 \int w_z(y)d\nu_R(z)=\alpha s^4,\qquad
 \int w_z(y)^2d\nu_R(z)=s^4,\qquad
 \alpha=(2\sqrt 2/\pi)^4.
$$
Write $A_z=\int w_z(y) D_y\,d\nu_b(y)$. Each $A_z u$ has zero
mean given the large-cube exterior. As in [the link proof](boxes.md#2-localizing-the-generator),
$$
 \alpha^2s^8G_b(u)^2\le V_R(u)\int\|A_z u\|^2d\nu_R(z).
$$
The difference between the last integral and $s^4\|L_bu\|^2$
equals the double integral over $y,y'$ of
$$
 -\tfrac12\langle D_yu,D_{y'}u\rangle
              \int (w_z(y)-w_z(y'))^2d\nu_R(z).
$$
Outside the neighbor cube the sign is favorable. Inside, the
integral of squared differences is at most
$s^4\pi^2|y-y'|^2/(R-b)^2$ by translation along the displacement
and orthogonality of the four weak derivatives. Use the half
sum of squared projection norms for the absolute inner product.
The row integral of $|y-y'|^2$ on the neighbor cube is
$(64/3)b^2(1+1/b)^6$ in $\nu_b$. Thus
$$
 \int\|A_z u\|^2d\nu_R(z)
 \le s^4\left[\|L_bu\|^2+\frac{C_b}{(N-1)^2}G_b(u)\right],
 \qquad C_b=\frac{32\pi^2}3(1+1/b)^6 .
$$
For the nonzero projection in (1) this proves
$$
 \boxed{\displaystyle
 F_N:=\frac{V_{Nb}(u)}{N^2 V_b(u)}
 \ \ge\ \frac{\alpha^2(1-1/N)^6}{C_b+\tau(N-1)^2}.}             \tag{2}
$$
The normalization $F_1=1$ is exact for **every** such $u$.

## 4. One finite list of end predictions

Use the [two-child calculation](boxes.md#5-an-end-to-end-test-using-only-two-predictions)
on this same $u$. At each parent, predict its exterior-centered
part from the exterior plus one exclusive end or the other.
Let $r=2\langle p,q\rangle/(\|p\|^2+\|q\|^2)$ with inner products
including translations, pin and exterior. Take $r=0$ for two zero
predictors. Use all four cuts successively, each shortening one
coordinate to $t=9/16$ of its length. At a given enlargement
from smaller to larger, if every $r\le r_*$ then
$$
 F_N\le q_* F_{tN},\qquad q_*=\left(\frac{27/32}{1-r_*}\right)^4 .
$$
This use of $F$ differs from the gradient normalization in boxes.md
only by a common factor. No hypotheses about the support of $u$
are needed. Iterate over $N=t^{-k}$. Any fixed $r_*<5/32$
gives a finite $k$ for which
$$
             q_*^k < \frac{\alpha^2(1-t^k)^6}{32\pi^2/3}.       \tag{3}
$$
Choose $\tau>0$ small enough and $b$ large enough to retain strict
inequality with the right side of (2). Now choose $\delta$ small
enough in (1). The conclusion is that **at least one of the $4k$
end overlaps exceeds $r_*$** whenever the pair of §2 exists.

| Proposed maximum $r_*$ | Sufficient rounds $k$ | Largest side divided by initial side |
|---:|---:|---:|
| 0 | 9 | 177.38 |
| 0.05 | 12 | 996.62 |
| 0.10 | 22 | 314271.07 |

These conservative constants make a literal large-volume experiment
expensive. They are sufficient and may be far from necessary. A
product of the individual factors $(27/32)/(1-r)$ over the $4k$
cuts below (2) also works. Uniform control at every cut is optional.

## 5. Quantifiers for the continuum problem

Choose a positive physical side $B$ and take $b=B/a$ with mesh $a$.
Fix $r_*,k,\tau$ in that order. Under the
[fixed-pin assumptions](fixed-pin.md#5-a-falsifiable-consequence-of-a-zero-gap),
a zero gap yields normalized predictions at two slices of a
persistent window more than $B$ apart in physical units with
$\delta$ arbitrarily small. Centering given the pin orbit implies
centering given the raw pin by gauge invariance. The volume can
accommodate the finite list of sides and the two slices before
passing to the cutoff limit at fixed period and then the chosen
large-volume limit. Even an extremely small fixed $\tau$ is
permitted. There is no cutoff-dependent tolerance on the
persistence error.

It would therefore suffice to prove the end bounds on these
spectral projections of actual predictions, uniformly on the
required tails. This does **not** follow by replacing $u$ by
$f$ in the ratios. Their denominators can be arbitrarily small.
The statement requires no stochastic gap in all sectors, no
initial conditional Poincaré estimate and no particular running
law for the finite inequalities. It supplies neither the end
estimate nor the construction of a Yang–Mills theory.

## 6. A two-copy version without spectral projection

There is a second test with no division by the possibly tiny
energy of a projected prediction. Work at finite cutoff and
volume first. Starting from the actual first predictor $f$ in §2
put $u_s=e^{-sL_b}f$ and
$$
        W_R=2\int_1^\infty V_R(u_s)\,ds .
$$
Here $s$ is update time. Each center has Poisson intensity
$d\nu_b$ and an event redraws its whole cube from the conditional
Wilson law. At a fixed lattice there are finitely many link
sets, so this defines the semigroup directly.

For any $R$ and center, take two copies of one equilibrium field.
Run independent updates for time $s$ in each and multiply their
final $f$ readings. The expected product is $E u_s^2$. Repeat
with an independent conditional redraw of the $R$-box in one
copy **before** the two evolutions. The expected product becomes
$E[(P_R u_s)^2]$ with $P_R$ the exterior projection at that center.
The difference is exactly the averaged conditional variance there.
Average with $d\nu_R$, including its covering factor.

**The energy budget.** Write $L=L_b$. In §2 use
$v=(I+L)^{-1} f$ and $d=\langle f,L(I+L)^{-1}f\rangle$.
Since $J_b\ge1$, the bound there implies $d^2\le\delta^2 J_b d$.
Thus $d\le J_b\delta^2$. On nonnegative spectral values $x$,
$1-e^{-2x}\le 3x/(1+x)$ and $xe^{-2x}\le x/(1+x)$.
Spectral integration using centering at the pin now gives
$$
 \begin{aligned}
 W_b&=\|u_1\|^2\ge1-3J_b\delta^2,\\
 2\int_1^\infty\|Lu_s\|^2 ds
    &=\langle u_1,Lu_1\rangle\le J_b\delta^2 .
 \end{aligned}                                                   \tag{4}
$$
Finiteness of the other integrals also follows at fixed volume.
For instance the conditional Wilson density is bounded above
and below relative to product Haar uniformly in the pin at each
fixed cutoff and period. The block form controls each covered
single-link form, hence their sum with a volume-dependent
constant. Product variance tensorization and density comparison
give a finite inverse gap there. None of those comparison
constants enter (4).

Use §3 with the extra measure $2\,ds$ in every inner product,
applying Cauchy once in the combined space. This yields
$$
 \frac{W_{Nb}}{N^2 W_b}
 \ge\frac{\alpha^2(1-1/N)^6}
 {C_b+(N-1)^2J_b\delta^2/W_b}.                                 \tag{5}
$$
The same proof of the end recursion applies to $u_s$ with $2\,ds$
included in both the numerator and denominator. Thus §4 works
for these **integrated** end tests as well. In particular one can
check the one-sided inequality
$2\langle p,q\rangle\le r_*(\|p\|^2+\|q\|^2)$ without forming a
ratio or testing all update times individually. The finite list
of sizes stays the same.

More directly, one can target the upper bound
$W_{Nb}<cN^2 W_b$ with a uniform $c$ strictly below
$\alpha^2(1-1/N)^6/(32\pi^2/3)$ at a single fixed $N>1$.
This would contradict (5) for sufficiently persistent predictions.
Neither that estimate nor a uniform bound on the late-time tail
is established. The infinite update integral is taken first at
each finite lattice. A short simulation cannot certify it.
