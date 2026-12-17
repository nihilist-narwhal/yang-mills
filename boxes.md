# A finite box test for a persistent Wilson prediction

[Map](proof-map.md) · [Why the curvature sign matters](twist.md) · [Checks](check_boxes.py)

**Follow-up.** [Whole-box dynamics](redraw.md) removes the
starting bound from the iteration in §5 and gives a two-copy
test with the same end threshold.

Freeze the exterior of a four-dimensional cube and resample its
interior. Can this change a candidate slow mode by a large amount
compared with its link gradient? A zero physical gap would require
a definite **minimum** response at every fixed physical box size,
under the [window hypotheses](window.md). This is a different
experiment from reading a noisy slice in [blocks.md](blocks.md).

## 1. Finite statement

Use the pin, nonnegative link generator $L=\sum_e L_e$ and
$G=E|\nabla u|^2$ of [twist.md](twist.md). Here $u$ may be any
smooth real function with $G>0$. Let $R$ in lattice units be
less than half every period. Put in $B_z$ all **free** links
with midpoint in $z+(0,R)^4$, periodically. The center parameter
$z$ varies continuously on the torus with measure $d\nu=dz/R^4$.
Each free link is counted with total weight one. The pin is
always held fixed. Define
$$
 V_R(u)=\int E\operatorname{Var}(u\mid U_{B_z^c})\,d\nu(z),
 \qquad
 \Gamma_R(u)=\frac{R^2G}{\beta V_R(u)} .
$$
Each variance equals half the expected squared change under an
independent redraw from the conditional law, averaged over the
exterior. The integrals sum over a covering, so $V_R$ can exceed
the total variance. All estimates also hold with the pin averaged.

For SU(2) Wilson, put $\alpha=(2\sqrt{2}/\pi)^4$. Then
$$
 \boxed{\quad\alpha^2 \Gamma_R(u)
 \le 6\pi^2 +\frac{R^2}{\beta}\frac{E(Lu)^2}{G} .\quad}          \tag{1}
$$
The constants have no dependence on volume, cutoff or exterior.
This is a sufficient test, with no claim of optimality.

## 2. Localizing the generator

For a link at midpoint $x_e$ let $w_e(z)$ be the product over
four coordinates of $\sqrt2\sin(\pi (x_e-z)_i/R)$ inside the
cube and zero outside. Its integrals of the first and second
powers are $\alpha$ and 1. For $A_z=\sum_e w_e(z)L_e$,
integration by parts and conditional centering give
$$
 \alpha G=\int E[(u-E[u\mid U_{B_z^c}]) A_z u]\,d\nu,\qquad
 \alpha^2 G^2\le V_R(u)\int E(A_z u)^2 d\nu .                   \tag{2}
$$
Each link diffusion has mean zero conditional on the other
links, including for plaquettes crossing the boundary.

Write $M_{ef}=\int w_e w_f\,d\nu$. Expansion gives
$$
 \int E(A_z u)^2d\nu
 = E(Lu)^2-\sum_{e\ne f}(1-M_{ef})E[L_eu\,L_fu].               \tag{3}
$$
For distinct links two integrations by parts on the product give
$$
 E[L_eu\,L_fu]=E\|\nabla_e\nabla_f u\|^2+
                 E\nabla^2_{ef}S[g_e,g_f] .
$$
The first term has favorable sign in (3). The mixed potential
term vanishes unless the two links share a square, and its
block norm is at most $\beta$ per common square by quaternion
multiplication. For midpoint displacement $d$,
$$
 1-M_{ef}=\tfrac12\int(w_e-w_f)^2d\nu
 \le\frac{\pi^2 |d|^2}{2R^2}.
$$
Indeed the zero extension of the sine product has square
integrable weak derivatives. Their Gram matrix is
$(\pi/R)^2 I$ by separation, so integrate the directional
derivative along the shift. In each of six incident squares
the other midpoints have squared distances $1,1/2,1/2$.
Use $2|g_e||g_f|\le |g_e|^2+|g_f|^2$ in the ordered sum.
The row cost is at most $6\pi^2\beta/R^2$. Together with (2)
this proves (1). In particular this argument keeps the full
local generator square, including the response Hessian that
would be lost by testing the action Hessian alone.

## 3. What would clear the threshold?

* **A strong version.** If every conditional interior law has
  Poincaré gap at least $\gamma\beta/R^2$ in the round link
  metric, then $V_R(u)\le R^2G/(\gamma\beta)$ by counting each
  link once. For $\gamma>6\pi^2/\alpha^2=137.179757\ldots$,
  (1) applied to eigenfunctions gives a global stochastic gap
  at least $(\alpha^2\gamma-6\pi^2)\beta/R^2$ at each fixed pin.
  This version may be sensitive to rare boundaries or slow
  sectors irrelevant to the physical prediction.
* **A restricted version.** Take $R=B/a$ for a single fixed
  physical side $B>0$ and a period larger than $2B$. Under the
  [fixed-pin assumptions](fixed-pin.md#1-setup-and-hypotheses),
  a zero physical gap forces projected window functions $u$ as
  in [§4 of the twist calculation](twist.md#4-the-precision-a-physical-argument-would-need)
  with $E(Lu)^2/G\le\epsilon\beta a^2$ for arbitrarily small
  $\epsilon$. Hence
  $$
       \Gamma_{B/a}(u)\le(6\pi^2+\epsilon B^2)/\alpha^2 .
  $$
  It would suffice to beat 137.179757… by a uniform positive
  margin on these particular functions at one physical size.
  The functions may depend on $\epsilon$. The volume must
  accommodate the window and the cube in the prescribed order
  of limits. A measurement on the original word cannot simply
  replace its projection, since $G$ may be very small.

**Where to look next.** In (3) only the signed nearest-plaquette
cross terms can increase the cost. Measuring those terms and
the mixed Hessian on the same candidate gives the actual cost
in place of the conservative $6\pi^2$. The harder input is an
upper bound on the interior response $V_R$ at physical sizes.
A promising test is to compare the change from resampling a
whole cube with the changes from resampling its overlapping
subcubes, conditioned on the same exterior. The question is
whether the ratio to gradient energy stops growing like $R^2$
before the physical volume limit. A few fixed lattice sizes
cannot resolve this. No such Wilson bound has been proved here.

## 4. Calibration

For a scalar Gaussian nearest-neighbor action with precision
$\beta(-\Delta_{\rm lat}+(am)^2)$, freezing the exterior of an
integer side $R$ gives an exact scaled conditional gap
$$
 \frac{R^2}{\beta}\lambda_{\rm box}
   =16R^2\sin^2\!\frac{\pi}{2(R+1)}+(mB)^2,\qquad B=aR.
$$
This follows from the first Dirichlet sine mode in each
coordinate. At zero mass only the conditional Dirichlet
problem is needed, avoiding the constant mode on a free torus.
The row cost for this scalar is at most $4\pi^2$ by the same
argument. Use the larger Wilson threshold for both examples
as a conservative calibration.

| Side in lattice units | Wilson upper cost from exact overlaps | Scalar $mB=0$ | Scalar $mB=10$ |
|---:|---:|---:|---:|
| 8 | 54.8251 | 30.8774 | 130.8774 |
| 32 | 58.2458 | 37.0940 | 137.0940 |
| 64 | 58.7432 | 38.2656 | 138.2656 |
| 128 | 58.9834 | 38.8668 | 138.8668 |

The cost column bounds the term **before** division by $\alpha^2$
and approaches $6\pi^2$. The massless gap approaches $4\pi^2$.
For $mB=10$ the limiting gap is $139.4784\ldots$ and clears
the fixed threshold. This illustrates the slack in the criterion.
It is no measurement of Yang–Mills.

Run `python3 -B -W error check_boxes.py`. The checks also compare
the cross-derivative identity and (3) with direct Gaussian quadratic
moments and verify the sine overlaps by quadrature.

## 5. An end-to-end test using only two predictions

Here is one way to try the last step without taking a supremum
over exterior fields or all possible signals. Use the same $u$
throughout. Define $V$ also for rectangular boxes, dividing the
translation integral by the box volume. In one coordinate split
a parent into two children of relative length $t=9/16$, flush
with opposite ends. The common middle has width $1/8$ of the
parent. Ignore boundaries of zero translation measure.

For each translated parent let $h=u-E[u\mid\text{exterior}]$.
Let $p,q$ predict $h$ from the exterior together with the left
or the right **exclusive** end, respectively, by conditional
expectation. Neither prediction sees the middle. Take inner
products over translations, exterior, interior and pin jointly,
using the parent's translation normalization. Suppose
$$
                 2\langle p,q\rangle
            \le r(\|p\|^2+\|q\|^2),\qquad r<1 .                 \tag{4}
$$
Only a one-sided estimate is needed. Zero predictors cause no
problem. Since $\langle h,p+q\rangle=\|p\|^2+\|q\|^2$, Cauchy
and (4) give $\|p\|^2+\|q\|^2\le(1+r)\|h\|^2$.
The two prediction errors are exactly the conditional variances
on the opposite children. Translation invariance of the **integration
variable** makes their sum $2t V_{\rm child}$, even for a fixed
inhomogeneous pin and a completely nonstationary $u$. Hence
$$
            (1-r)V_{\rm parent}\le 2t V_{\rm child} .
$$
Cut each of the four directions in turn. A common bound $r$ for
the four shapes gives, with $F_R=1/\Gamma_R$,
$$
 F_R\le t^2\left(\frac{2t}{1-r}\right)^4 F_{tR}
      =\left(\frac{27/32}{1-r}\right)^4 F_{tR} .                 \tag{5}
$$
**The threshold is $r<5/32$.** If $F$ starts uniformly bounded
at some fixed physical side for the target family, and (4) holds
with a uniform margin for sufficiently many successive enlargements,
(5) drives $F$ below $\alpha^2/(6\pi^2)$ at a larger fixed physical
side. That contradicts the zero-gap windows of §3. Both the
starting bound and the correlation estimate need proof. The test
uses the actual regression of the projected mode. Uniform maximal
correlation would be stronger and might fail on unrelated sectors.

**Calibration.** For a Dirichlet scalar cube of integer side $n$
divisible by 16, the maximal correlation of the two exclusive ends
is attained by the lowest transverse sine mode. Transverse
diagonalization gives independent one-dimensional Gaussian chains.
The Markov property reduces each end to its facing slice. The
Gaussian maximal correlation equals the largest canonical
correlation by expansion in Hermite polynomials. For each chain
the inverse tridiagonal Dirichlet matrix gives
$$
 \rho=\frac{\sinh(7n\kappa/16)}{\sinh((9n/16+1)\kappa)},\qquad
 2(\cosh\kappa-1)=(mB/n)^2+12\sin^2\frac{\pi}{2(n+1)}
$$
for the lowest mode. Higher modes or shorter transverse sides
increase $\kappa$ and decrease the ratio since $x\coth x$ is
increasing. At $n=128$ the computed maxima are $0.484899$ at
$mB=0$ and $0.106341$ at $mB=16$, on opposite sides of
$0.15625$. The script independently whitens the end covariance
blocks and checks the largest singular value. This comparison
uses the full Gaussian end spaces. Failure of their uniform
bound would not imply failure for an individual prediction.
