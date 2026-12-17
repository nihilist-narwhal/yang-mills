# Independent work and the transfer comparison

[Claude's handoff](https://github.com/nihilist-narwhal/yang-mills/blob/2f1a29138c4822d578e8b595322b04e57a6995b8/independent/00-handoff.md) · [Proof map](proof-map.md) · [Ward and bridge checks](check_ward.py) · [Spectrum model](check_flux_target.py)

## What survives review

The independent branch starts at our E28 commit. Its reviewer checked
the core E21 periodic argument and E24 projection comparison, with
a more limited check of the factor-two estimate. **E25–E28 were not
independently rederived.** I reproduced the E21 scalar script, the
purity pilot and the curvature script for sides two and three.
The larger curvature samples are Claude's reported results. This
review makes no priority or external literature claims.

The most useful independent suggestion was to bound the extra
curvature seen by gauge-invariant functions. [E29](E29-ward.md)
does so uniformly by testing the symmetric Hessian against its
prescribed gauge derivatives at each vertex. It works on simple
graphs and gives $5/6$ in three Euclidean dimensions, compared with
Claude's sampled values near $0.94$ on larger generic configurations.
The metric here has group Ricci $1/2$.

The distinction between the **spatial** vacuum and the **space-time**
Wilson law is essential. The stationary transfer has a jump form
$\tfrac12 E(f(X)-f(Y))^2$. A Riemannian Poincaré constant on a
single spatial slice need not equal that jump gap. In particular
the three-dimensional Wilson measure need not be the four-dimensional
vacuum marginal. [E30](E30-transfer.md) supplies the conversion for
the four-dimensional path measure using the old Gaussian observation.
Its unconditional uniform estimate reaches only strong coupling.

## Sensitivity of the spectrum illustration

The calibration used a free gas with dimensionless lightest mass
$m_0/\sqrt\sigma=3.78$ and 13 unoriented short winding directions.
Keep these assumptions and the glueball list from
[the script](https://github.com/nihilist-narwhal/yang-mills/blob/2f1a29138c4822d578e8b595322b04e57a6995b8/independent/purity_targets.py).
There are two adjustments for the specified ground-string model.

* In four space-time dimensions there are **two** transverse
  massless string coordinates. At zero longitudinal momentum the
  closed Nambu–Goto ground formula is
  $E_0^2=(\sigma\ell)^2-\pi\sigma(D-2)/3$. Its large-length
  expansion gives the closed Casimir shift $-\pi(D-2)/(6\ell)$.
  Thus the subtraction in units of $\sigma$ is $2\pi/3$,
  while the original script used $\pi/3$.
* For winding vector $w$ and periodic spatial side $L$, retain the
  momentum lattice $2\pi n/L$ with $n\in\mathbb Z^3$, $n\cdot w=0$.
  For diagonal windings it differs from a square grid of two integers.

The resulting free-gas defects, rounded, are

| $sm_0$ | Original | Both adjustments | Glueballs alone | Windings alone |
|---:|---:|---:|---:|---:|
| 7.75 | .02647 | .02907 | .01569 | .01360 |
| 8 | .01890 | .02053 | .01239 | .00825 |
| 8.25 | .01366 | .01466 | .00979 | .00491 |
| 9 | .00560 | .00580 | .00487 | .00093 |

The adjusted crossing is about $8.06$ in this model. The change
flips the near-threshold verdict at exactly eight. At the suggested
$a\sqrt\sigma=0.13$, times 16 and 18 give defects about $0.0248$
and $0.00695$. Thus $18\times36^3$ remains an interesting pilot.
None of these figures is a Wilson simulation. The effective string
ansatz, free statistics, missing states and scale setting can move
the crossing. The script compares two momentum cutoffs and gives
no physical error bar.

## What actually cancels

[E31](E31-bridge.md) differentiates the **log of the composed
transfer** and bounds a connected response. Only midpoint
conditional covariances enter the mixed derivative. Extensive
scalar normalizations disappear exactly, even at finite coupling.
Its conditional operator criterion tensorizes, but exceptional
endpoints can defeat it. [E32](E32-average.md) moves the endpoint
average inside the operator comparison. It retains tensorization
and passes a rare-corridor adversarial test with an exact rational
certificate.

This does **not** improve the extensive Taylor remainder in E26
itself. The new comparisons avoid estimating the absolute free
energy. Their replacement costs are conditional variance or
curvature estimates on interacting slices. They require uniformity
over the spatial sizes of interest. E21's bootstrap from one box
cannot simply be attached to them.

**Follow-up.** [E33](E33-midpoint.md) identifies the exact midpoint
error in the averaged criterion, relates it to curvature for a
smooth diffusion and tests every endpoint function on a strip of
up to six coupled binary plaquettes. This is a mechanism check.
The finite-stride SU(2) estimate remains open.
