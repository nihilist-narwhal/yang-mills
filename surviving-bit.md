# A soft Wilson mode really does protect a classical bit

[Map](proof-map.md) · [Designed erasure](finite-code.md) · [Transfer](valley.md)

**The distinction between two noises.** On the finite spatial
SU(2) torus a soft excitation in the trivial flux sector gives
a bit that survives **every** update of one slice that preserves
its equilibrium joint law with an untouched neighboring slice.
The designed noise of [finite-code.md](finite-code.md) erases
even this bit. The estimates quantify what a proof connecting
these two classes of errors must overcome.

## 1. A uniform encoding that tolerates spikes

Use the positive real normalized Wilson transfer $K$, with
$K\Omega=\Omega$ and strictly positive unit ground vector
$\Omega$. Write $d\mu=\Omega^2 dU$. For a time separation of
$m$ lattice steps draw the stationary pair $(X,Y)$ with
density $\Omega(x)K^m(x,y)\Omega(y)$ relative to two Haar
measures. Work on gauge orbits. The conditional expectation
operator $P$ has $P f=\Omega^{-1} K^m(\Omega f)$.

Take any unit real $v\perp\Omega$ and put $f=v/\Omega$.
No uniform pointwise bound is imposed. Assume
$\|K^m v\|\ge q$ for $0\le q\le1$. For an eigenvector of
energy $E$ in lattice units, $q=e^{-mE}$ works. Equivalently,
for the pair above,
$$
              E\operatorname{Var}(f(X)\mid Y)\le1-q^2 .
$$

Encode opposite messages in the orthogonal vectors
$\psi_+=\cos t\,\Omega+\sin t\,v$ and
$\psi_-=-\sin t\,\Omega+\cos t\,v$. The diagonal slice
laws differ by $d_t\,d\mu$ where
$$
 d_t=(1-f^2)\cos(2t)+2 f\sin(2t).
$$
Since $(1-f^2)^2+4f^2=(1+f^2)^2$, averaging
$\frac12 E_\mu|d_t|$ over $t$ uniform on $[0,\pi]$ gives
$2/\pi$. Fix a maximizing $t$. This selection uses both the
population contrast and the interference of the two wavefunctions.
A rare peak of $f$ can suppress $E|f|$, but cannot suppress
both contrasts.

## 2. The admissible errors

Allow any joint realization of $(X,Y,X')$ for which both
$(X,Y)$ and $(X',Y)$ have the specified stationary pair law.
For example redraw any subsets of $X$ conditional on $Y$ and
the other links, in any fixed schedule, using the actual pair
law. This includes a full independent redraw given $Y$.
A single operation on slice records first samples $Y$ conditional
on the input $X$ and then uses the chosen coupling. The
operation is the same for both inputs and the decoder receives
only $X'$. The stationary requirements refer to the vacuum
input, not the two tilted message distributions.

For every such operation, the **same** encoding and the same
test $\operatorname{sign} d_t(X')$ give output total variation
distance at least
$$
             \boxed{\quad 2/\pi-2\sqrt{1-q^2} .\quad}       \tag{1}
$$
In fact $\|f(X)-f(X')\|_2\le2\sqrt{1-q^2}$ by comparison to
the common conditional mean given $Y$. The output density
difference relative to $\mu$ is $E[d_t(X)\mid X']$. Testing
against the prescribed sign loses at most
$$
 \tfrac12 E|d_t(X)-d_t(X')|
 \le\tfrac12\|f(X)-f(X')\|_2
         \|(f(X)+f(X'))\cos(2t)-2\sin(2t)\|_2 .
$$
The second norm is at most two because the sum is centered
and has second moment at most four. This proves (1).

[check_bit.py](check_bit.py) tests three couplings on a two-state
chain. With stationary rare mass $10^{-8}$, $E|f|$ is only
$0.0002$ while the optimized input distance is one. At $q=0.999$
the independent conditional redraw leaves distance $0.998001$.

## 3. A test with an actual gap consequence

If an admissible error has output distance at most $d<2/\pi$
on **all** the indicated pairs for real $v$ in the
vacuum-orthogonal neutral sector, then
$$
 \|K^m\|_{\rm neutral,\perp}
       \le \sqrt{1-((2/\pi-d)/2)^2}<1 .                         \tag{2}
$$
The transfer is real, so the real norm suffices. With $m$
corresponding to a fixed physical stride this is a sufficient
finite-volume test. A common bound over the regulators would
give the physical conclusion only with reconstruction, passage
to the limits and totality of the tested sector. This does
not prove the estimate in four-dimensional Yang–Mills.

For an eigenvector in the band of [finite-code.md](finite-code.md)
with trivial flux, the designed channel gives distance at most
$\epsilon$ for the same pair by (1) there. Its effect on
diagonal laws is just the independent frame rotations, since
the phase multipliers do not change diagonal readings. These
rotations alone make the output diagonal exactly Haar, even
before averaging the phases. Thus no exact implementation of
that diagonal channel by the admissible errors is possible
when the lower bound above is positive. In particular it would
also have to preserve the generally non-Haar vacuum marginal.

A more relevant test is to replace Haar erasure by erasure to
the vacuum marginal and allow a fixed error $d$. The open
problem is to obtain such a result on the indicated binary
tests under physical updates. Preserving the marginal alone
is insufficient: ignoring $X$ and resampling from $\mu$ would
pass trivially. Preserving the pair with the nearby slice is
the essential dynamical constraint.
