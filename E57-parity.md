# E57. What antipodal parity matching buys

[Switching obstruction](E56-switch.md) · [Residual series](E58-residual.md) · [Data](parity_samples.txt) · [Repeats](parity_repeat.txt)

Use an $L\times L$ square. Let $Z_\pm(\alpha)$ have horizontal
rotation by $\alpha$ and vertical twist $\pm I$. Set
$Y_\pm=-(\log Z_\pm)''(0)$, $r=Z_-(0)/Z_+(0)$ and
$$
 Z_{\rm match}(\alpha)=(Z_+(\alpha)^2+Z_-(\alpha)^2)/2 .
$$
This is the sum over two replicas with matching total vertical
winding parity. At zero angle the first derivatives vanish by
reflection. The split of the width gain is exactly
$$
 S_1=-\frac{r^2}{1+r^2}(Y_+-Y_-),\quad
 S_2=-\tfrac12\left(\log\frac{Z(L,2L;\alpha)}
                                   {Z_{\rm match}(\alpha)}\right)''(0),
 \quad B_1=S_1+S_2 .
$$
For real angles the ratio in $S_2$ is bounded by one. In vertical
transfer, split by global inversion. The numerator sums squared
eigenweights and the denominator sums the squares of the two
sector masses. This aggregate bound requires no E56 pointwise
inequality and does not order the curvature.

**Verdict.** $S_1<0$ at both ends of the temperature range at
each fixed size, and for all positive couplings at $L=2$.
A uniform all-coupling proof remains open. The sign does not
follow just from $Z_-\le Z_+$.

## 1. High temperature and the length-two exception

E54's simple cycles of length $2L$ winding both ways change sign
under the antipodal twist. For $t=\beta/3$ this gives
$$
 Y_+-Y_-=4L[\binom{2L}L-2L]t^{2L}+O_L(t^{2L+1}).
$$
E58 gives a second derivation. At $L=2$ each horizontal current
is identically zero and antipodal vertical bonds cancel pairwise.
Thus $Y_-=(2\beta/3)[\coth(2\beta)-1/(2\beta)]$. The remaining
three doubled bonds around the periodic square strictly increase
the horizontal dot product relative to this isolated dimer, by
the increasing path weight in E54, section 3.

## 2. Fixed size, low temperature

For $L\ge3$ set $a=\pi/L$, $c=\cos a$, $s=\sin a$.
The minimum action for the antipodal twist is $E=L^2(1-c)$.
Indeed the lowest Fourier modes are constant horizontally and
have vertical frequencies $\pm a$. Imposing unit length gives
precisely the profiles
$$
        n_y=e\cos(ay)+f\sin(ay),\qquad |e|=|f|=1,\ e\cdot f=0 .
$$
The length equation separates the constant and first sine and
cosine harmonics of $2ay$ for $L\ge3$. This manifold has
dimension three, versus two for the periodic minima.

Use the in-plane tangent $t_y=-e\sin(ay)+f\cos(ay)$ and the
normal $b=e\times f$. The tangent fluctuation $u t_y+v b$
has periodic $u$ and antiperiodic $v$. Write
$x=\sin^2(k/2)$, $y'=\sin^2(q/2)$, $k,q\in2\pi\mathbb Z/L$.
The two Hessian eigenvalues are
$$
 4(x+c y'),\qquad
 4(x+c y'+s\sin(q)/2),
$$
using frequency $q+a$ for $v$. These follow by expanding the
unit-length constraint to second order. The only zeros are the
constant $u$ and the two lowest $v$ modes, exactly the tangent
space of the minimum manifold. Compact fixed-dimensional Laplace
asymptotics therefore give
$$
 r\sim C_L\sqrt\beta\, e^{-\beta E},\qquad C_L>0.
$$
At $L=2$ the two independent rows give four zero directions and
$r\sim C_2\beta e^{-4\beta}$. The exponential rate of $r^2$ at
fixed size is $2E$, tending to $\pi^2$ only as $L$ grows.

For $k\ne0$ put
$$
 p=(x+y')^{-1},\quad u_*=(x+c y')^{-1},\quad
 v_*=\tfrac12\sum_{\pm}(x+c y'\pm s\sin(q)/2)^{-1}.
$$
Then
$$
 \lim_{\beta\to\infty}(Y_+-Y_-)
 =\frac1{3L^2}\sum_{k\ne0,q}
 [x(u_*+v_*-2p)+x(1-x)(u_*v_*-p^2)]>0 .                     \tag{1}
$$
For detail, rotational averaging gives the exact diamagnetic
term and the squared total vector current divided by three,
as in E50. Horizontal differences kill all $k=0$ modes.
The horizontal energy correction uses the sum of the two
propagators. In the total current, the linear term telescopes
in each row. The quadratic term is
$\sum_{i,y}n_y(u_{i,y}v_{i+1,y}-v_{i,y}u_{i+1,y})$
in rescaled fluctuations. Its squared expectation contracts
the two independent propagators with multiplier $4\sin^2 k$.
The dot product $n_y\cdot n_z=\cos(a(y-z))$ averages the two
vertical shifts of the normal propagator, giving $v_*$.
With the factors of four from the Hessians this yields (1).
The normal Hessian is strictly positive off the tangent space,
so the same fixed-size Gaussian moment argument as E50 applies.
Finally $v_*\ge u_*\ge p$ by convexity, with strict contribution
for $y'>0$. The limits at $L=2,4,8,16$ are approximately
$.08333,.05919,.03124,.02031$. At length two use the independent
rows directly or count the four zero modes.

## 3. An unsigned estimator for the antipodal ratio

Condition on all absolute component values of the periodic spins.
The three sign systems are then independent ferromagnetic Ising
models with edge strengths $\beta |n_i^a n_j^a|$. In each color
open equal-sign edges independently with probability
$1-e^{-2\beta |n_i^a n_j^a|}$. Let $G$ be the event that no
open color graph has a cycle crossing the vertical seam oddly.
Then **$r=\Pr(G)$**. In the bond expansion changing the seam
sign changes the equality constraints only. There are still two
colorings per component precisely when the constraints are
consistent. Integrating the absolute values proves the identity.
This gives a probability representation for the aggregate ratio.

This also gives a precise candidate comparison. For a common
real horizontal rotation the componentwise sign expansion no
longer decouples. One may instead use E55 with either transverse
sign, since $-I$ commutes with column rotations. If $Q_m^\pm$
denotes the magnetic charge trace, a sufficient condition for
$Y_+\ge Y_-$ is that $Q_m^-/Q_m^+$ be nonincreasing in $|m|$,
by the covariance inequality with $m^2$. **This stronger property fails** even
between charges zero and one at every fixed $L\ge3$ for
sufficiently large $\beta$.

To prove it let $f_\tau(\alpha)=Z_\tau(\alpha)/Z_\tau(0)$ and
integrate on $[-\pi,\pi]$. Then
$$
 1-Q_1^\tau/Q_0^\tau =
 \frac{\int(1-\cos\alpha) f_\tau(\alpha)\,d\alpha}
      {\int f_\tau(\alpha)\,d\alpha}.
$$
For the periodic sign the numerator is at least $c_L/\beta$.
Indeed require all $L^2$ spins to be within $\beta^{-1/2}$ of
the rotation axis at the north pole. The volume is of order
$\beta^{-L^2}$, the Boltzmann penalty relative to perfect
alignment is bounded, and the zero-angle integral after removing
the common maximum is of order $\beta^{1-L^2}$. For fixed
nonzero angle the minima are exactly the two aligned poles.
Their Hessians are positive definite since a parallel tangent
vector would have to be fixed by the nontrivial rotation.
Thus $f_+(\alpha)\to0$ almost everywhere and $0<f_+\le1$
by the nonnegative charge traces. The denominator tends to zero.

For the antipodal sign write $H_x$ for the horizontal sum of
$1-n_i\cdot R_{ij}n_j$ and $H_y$ for its vertical analogue.
Telescoping once around each row starting at each site, followed
by Cauchy–Schwarz, gives
$$
 H_x(\alpha)\ge (1-\cos\alpha)L^{-2}\sum_i |n_i^\perp|^2 ,
$$
where the perpendicular component is relative to the twist axis.
On the compact set of minimizers of $H_y$ each column spans
a plane by section 2. Hence the sum is bounded below by a
strictly positive constant in a neighborhood of that set.
Outside it $H_y-E$ has a positive lower bound. Consequently
$H_x(\alpha)+H_y-E\ge c_L\alpha^2$ everywhere. Also the
horizontal paths starting at the seam endpoints bound the
squared mismatch of each endpoint with its rotated self by
$2L$ times the row energy. The triangle inequality across the
seam now gives $H_x(0)\le C_L H_x(\alpha)$.
Averaging the two lower bounds and applying zero-angle Laplace
estimates at a fixed fraction of $\beta$ gives
$f_-(\alpha)\le C'_L e^{-c'_L\beta\alpha^2}$.
Jensen's inequality at the seam and reflection symmetry give
$f_-(\alpha)\ge e^{-L\beta(1-\cos\alpha)}$.
The antipodal quotient of integrals is therefore $O_L(1/\beta)$.
The periodic quotient divided by $1/\beta$ diverges. This proves
$Q_1^-/Q_0^->Q_1^+/Q_0^+$ while (1) still holds.

In the longer $L=16,\beta=2$ run the ratio of these two
normalized first charges is $1.146\pm.007$. The second-charge
ratio is $.809\pm.010$. This illustrates why one must retain
compensation between sectors.

## 4. Numerical checks of the split

[Sampler](check_parity.cpp) · [Driver](sample_parity.py) · [Analysis](check_parity.py)

We estimate $r$ by the preceding sign-cluster identity on periodic
spins and the three stiffnesses by E55's integrated-angle chains
with independent seeds. Eight runs per geometry, 16,000 sweeps
per run (10,000 at size 16), plus one fifth for warmup. Selected
results below use the longer independent repeats at $(2,1)$ and
$(16,2)$, with respectively 120,000 and 50,000 sweeps per run.
Errors are delete-one standard errors across runs. These do not
cover mixing or truncation bias. The Fourier sums stop at charge
20. Rare-event estimates of $r$ have limited relative accuracy
at large $\beta$.

| $L$ | $\beta$ | $r$ | $Y_+-Y_-$ | $S_1$ | $S_2$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 1 | .242 | .0460 ± .0004 | −.00254 | −.0033 ± .0004 |
| 4 | 1 | .557 | .0492 ± .0010 | −.01165 | −.0046 ± .0009 |
| 4 | 1.5 | .086 | .1169 ± .0019 | −.00086 | −.0077 ± .0012 |
| 8 | 1.5 | .171 | .1078 ± .0019 | −.00305 | −.0114 ± .0025 |
| 8 | 2 | .013 | .0763 ± .0027 | −.000013 | −.0071 ± .0039 |
| 16 | 1.5 | .368 | .0807 ± .0020 | −.00961 | −.0123 ± .0038 |
| 16 | 2 | .022 | .0476 ± .0038 | −.000024 | +.0014 ± .0033 |

The initial size-16 run at $\beta=2$ gave $S_2=.0173\pm.0055$.
The longer run did not reproduce this apparent positive signal.
The sign of the residual is unresolved there. All measured
stiffness differences were positive. This is evidence only.

~~~sh
g++ -std=c++17 -Wall -Wextra -Werror -O3 check_parity.cpp -o /tmp/parity
python3 -B -W error sample_parity.py /tmp/parity > parity_samples.txt
python3 -B -W error sample_parity.py /tmp/parity repeat > parity_repeat.txt
python3 -B -W error check_parity.py
python3 -B -W error check_parity.py parity_repeat.txt
~~~
