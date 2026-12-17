# A shared exterior can turn a quadratic signal into a linear one

[Whole-box criterion](redraw.md) · [Original end test](boxes.md#5-an-end-to-end-test-using-only-two-predictions) · [Checks](check_anchor.py)

In a three-color Gaussian field an isolated singlet starts in
degree two. It is tempting to square the one-color transmission
coefficient. Both predictors in the box test also know the
exterior. It can supply the other color vector in a scalar
product. The effect occurs even for **one fixed gauge-invariant
observable in a four-dimensional SU(2) Wilson box**.

For each end take the conditional expectation of the exterior-centered
target given the exterior and that end. For predictions $p,q$ use
$r=2E[pq]/E[p^2+q^2]$. The Wilson test below fixes a single box
and boundary. The gap criterion averages numerator and denominator
over all exteriors and translations and uses a special projected
target. The example tests the symmetry argument only.

## 1. The calculation behind both experiments

Let $X$ be a centered isotropic Gaussian triplet, $M$ a known vector
and $H=|X+M|^2$. Suppose its linear inputs $X$ have conditional
expectations $X_L,X_R$ on two Gaussian end spaces. Per coordinate
let $\operatorname{Var}X_L=\operatorname{Var}X_R=v$ and
$\operatorname{Cov}(X_L,X_R)=v\rho$, with independent colors.
The predictions of centered $H$ are
$$
             p=|X_L|^2-3v+2 M\cdot X_L,\qquad
             q=|X_R|^2-3v+2 M\cdot X_R .
$$
Wick's formula gives
$$
            r=\frac{3v\rho^2+2|M|^2\rho}{3v+2|M|^2}.             \tag{1}
$$
For an independent random exterior vector replace $|M|^2$ by its
expectation when averaging the two moments. Here $\rho$ is the
correlation of the **actual linear predictions**. It need not be
the maximal correlation of the ends.

## 2. A soft scalar singlet

Take three independent periodic Gaussian fields of precision
$-\Delta_{\rm lat}+m^2$, $m>0$ in lattice units. Let $Z$ be the
sum on the whole torus divided by its per-color standard deviation
$\sqrt{\mathrm{volume}}/m$. Use the global rotation singlet $|Z|^2$.
In a box of side $n$ the conditional decomposition is $Z=M+X$,
where $M$ is the exterior prediction. The independent residual
$X$ has the law of the correspondingly normalized sum of a
Dirichlet Gaussian field. At fixed box and torus as $m\downarrow0$,
$v\to0$ and $E|M|^2\to3$. Thus (1) tends to $\rho$.
The test with the known exterior component first removed, $|X|^2$,
gives $\rho^2$. These are different targets. Positive $m$ avoids
a singular constant mode. This is a soft-mode comparison.

The script uses the three transverse Dirichlet sine transforms.
For each transverse eigenvalue $\lambda$ the remaining chain has
precision with diagonal $2+\lambda$ and neighbors $-1$. In the
massless limit only odd sine indices contribute to the sum.
Put $i=7n/16$, $j=n+1-i$ and $\cosh\kappa=1+\lambda/2$.
With $C$ the inverse chain matrix, the variance of the predicted
sum is the variance of the whole sum minus the Dirichlet sum
variance on $n-i$ sites. Its cross covariance is
$$
       C_{ij}\left[1+d(i-1)+d(n-i)\right]^2,\qquad
 d(l)=\sum_{s=1}^l\frac{\sinh(s\kappa)}{\sinh((l+1)\kappa)} .
$$
Indeed after conditioning on the facing site the predicted sum
has coefficient in brackets there, and the two end remainders
are independent of each other and of the facing pair. Sum the
variances and covariances with squared transverse weights before
dividing. Dense regression independently checks sampled modes.

| Side $n$ | Isolated residual $\rho^2$ | Shared exterior, limiting $r$ |
|---:|---:|---:|
| 32 | 0.076051 | 0.275773 |
| 64 | 0.085585 | 0.292549 |
| 128 | 0.091145 | 0.301903 |

## 3. A conditional four-dimensional Wilson example

Fix $n$ divisible by 16, $N=n+1$. In a larger SU(2) lattice away
from the pin take vertices $0,\dots,N$ in each coordinate. Freeze
all links tangential to the boundary at one. The free edges in
direction $\mu$ have transverse coordinates $1,\ldots,n$ and
starting coordinate $0,\ldots,n$ along $\mu$. These are exactly
the links with midpoint in $(1/4,N-1/4)^4$. Every plaquette
touching a free edge lies in the closed brick. Use direction zero
for the cut. Its two exclusive ends have spatial slices $1,\ldots,i$
and $j,\ldots,n$. Their temporal edges have both endpoints in
the corresponding end including the boundary. This follows by
cutting the midpoint interval at relative positions $7/16,9/16$.

**Observable.** At slice $s$, for each $(x_2,x_3)$ take the straight
line of links in direction 1 between opposite walls. Complete it
to a based loop $W$ using only boundary paths to a common boundary
root. Let
$$
 \phi(l)=\sqrt{2/N}\sin(2\pi l/N),\qquad
 Y_s=\sum_{x_2,x_3=1}^n
      \frac{\phi(x_2)\phi(x_3)}{\sqrt N}\operatorname{Im}W_{s,x_2,x_3}.
$$
Let $C$ be another loop at the root going out into the exterior.
Take the gauge-invariant observable
$$
        H=\left|\tfrac12(Y_{n/2}+Y_{n/2+1})+
                   \operatorname{Im} C\right|^2 .                \tag{2}
$$
At each fixed $n$ use two sets of exterior data, one with $C=1$
and one with $C=\exp(M/\sqrt\beta)$ for a fixed imaginary quaternion
$M$. A remote edge of $C$ can implement the change without touching
the closed brick. The conditional interior law is identical. The
exterior enters the response through the observable. All loop
vectors transform by the same adjoint rotation at the root.

**Fixed-size weak-coupling limit.** Gauge fix the first $n$ links
on each direction-1 line to one by transformations at interior
vertices. This is a rooted forest with product Haar Jacobian.
The removed gauge variables are independent Haar. Fixing the two
ends in these coordinates uses only their own lines, and the
temporal edges inside an end need only gauge variables there.
Consequently conditioning on raw end data for (2) gives the same
prediction as conditioning on its gauge-fixed end data.

The minimum of the gauge-fixed action is unique. Zero curvature
on the contractible brick gives a pure gauge, constant on the
connected boundary and fixed by the forest. The same argument
for real edge cochains gives a positive definite quadratic
form on the remaining coordinates. In coordinates
$U_e=\exp(A_e/\sqrt\beta)$ the limiting density is proportional to
$\exp(-\|dA\|^2/2)$, in three independent real colors, with
tangential boundary entries zero. The leading term of
$\sqrt\beta Y_s$ is the same weighted sum of the line integrals of
$A$, denoted $X_s$.

For clarity, this limit passes to prediction moments. In the
principal charts the normalized scaled densities converge locally
uniformly with a Gaussian upper bound depending on $n$, by the
positive Hessian near the minimum and compactness off it.
$\beta H$ is bounded by a fixed polynomial in the scaled variables
using the loop product bound. Conditional means are ratios of
integrals over the complementary coordinates, with positive
limiting marginal density. They converge uniformly on compact
sets of end inputs. Conditional Jensen bounds their fourth
moments by those of $\beta H$ to the fourth power. Tightness and
uniform integrability give convergence of the joint second
moments, including the cross term. Scaling by $\beta$ does not
change $r$.

**Which mode survives?** Before fixing the linear gauge, let
$V(x)$ have just component 1 equal to
$x_s\phi(x_2)\phi(x_3)/\sqrt N$ constant along each line, with
$x_0=x_N=0$. Its weighted line sums are $x_s$. Summation by parts
gives, per color,
$$
 \langle dA,dV(x)\rangle
   =\sum_{s=0}^{n}(X_{s+1}-X_s)(x_{s+1}-x_s)
       +8\sin^2(\pi/N)\sum_{s=1}^n X_s x_s .
$$
The mixed terms telescope in direction 1 with zero tangential
boundary values. The other two spatial contributions are the
Dirichlet sine eigenvalues. Subtract the forest gauge gradient
from $V$ to put it on the fixed slice. This changes neither
curl nor line sums. Hence the mode $X$ and the remaining field
with zero line sums are independent by Gaussian orthogonality.
Restriction of the fixed representative of $V$ to an end depends
only on the $x_s$ in that end. The end sees its own $X_s$ exactly
and the independent remainder gives no extra prediction.

Thus $X$ is a Dirichlet chain with
$\cosh\kappa=1+4\sin^2(\pi/N)$. For the average of the two
central sites, its left and right predictions are equal multiples
of the facing values by reflection and the Markov property. The
inverse tridiagonal matrix gives
$$
       \rho=\sinh(i\kappa)/\sinh(j\kappa).
$$
Use (1) with $v$ the variance of one predicted central average per
color. At $n=128$, $v\simeq2.25146$. Even a vanishing exterior
angle can change which side of $5/32=0.15625$ the test lands on.

| Side $n$ | $M=0$ | $|M|^2=3v$ | Linear prediction $\rho$ |
|---:|---:|---:|---:|
| 32 | 0.068455 | 0.197244 | 0.261638 |
| 64 | 0.085548 | 0.223506 | 0.292486 |
| 128 | 0.096126 | 0.238736 | 0.310041 |

The strict crossing at $n=128$ also follows from $0.30<\rho<0.32$
in the displayed hyperbolic formula. It persists at sufficiently
large finite $\beta$ for fixed $n$ and nearby boundary data by
continuity of the finite integrals. This says nothing quantitative
about the probability of such boundaries in a physical volume.

## 4. Implication and limits

A color-neutral observable need not be quadratic in the **unknown**
field once its exterior is given. Relative orientations to the
exterior can appear at first order. The important next test is
whether the actual slow projections in [redraw.md](redraw.md)
retain such a component after averaging over the pin and exterior.
The conditional example does not identify those projections.
Sending $\beta$ to infinity at fixed $n$ gives no uniform estimate
at $n$ of order inverse mesh.

Run `python3 -B -W error check_anchor.py`. It checks the full curl
identity on a random variation, the chain calculation against
matrix inversion, and the color moments by Gaussian quadrature.
The numbers are limiting calculations, not Wilson simulation data.
