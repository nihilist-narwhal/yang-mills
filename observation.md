# Near contraction by revealing the sum of two slices

**Status.** An exact interpolation, an open sufficient inequality,
and a failure of a natural stronger bound on the interacting
Wilson law. The observation at the final precision is equivalent
to the midpoint of the [Brownian bridge](bridge.md). The
intermediate observations below follow a different path.

## 1. A finite precision at which the coupling disappears

Orient one step outwards from the word. Condition on the remote
pin $P$ when working on a circle. As in §4 of the bridge argument,
use the lifted law
$$
  \mu_P(dx,dy)\propto l_P(x)r_P(y)e^{\beta\langle x,y\rangle}dx\,dy .
$$
The magnetic factors and both exterior arcs are allowed here.
The two norms are constant in the normalized link embedding.
Let $f=f(P,[X])$ be any real square-integrable incoming prediction
on the orbit of the nearer slice. Put $S=X+Y$ in the ambient
Euclidean link space and, independently of the original pair,
take a standard Brownian motion $B$ there. Observe
$$
 Z_t=tS+B_t,\qquad 0\le t\le\beta .
$$
This $t$ is observation precision, with no units of lattice time.
The posterior given the observation history and $P$ depends only
on $P,Z_t$. The likelihood is
$\exp(\langle Z_t,S\rangle-t\|S\|^2/2)$, by the Gaussian drift
formula. Thus the posterior at $z$ has density proportional to
$$
 l_P(x)e^{\langle z,x\rangle}
 r_P(y)e^{\langle z,y\rangle}
 e^{(\beta-t)\langle x,y\rangle}.                            \tag{1}
$$
At $t=\beta$ the two endpoints are independent given $P,Z_\beta$.
Only the interface coupling was changed.

Write $E_t$ for posterior expectation and put
$$
 R(t)=E\operatorname{Var}_t f,\qquad
 c_f(t)=\frac{E\|\operatorname{Cov}_t(f,S)\|^2}{R(t)} .
$$
All outer expectations include the pin if present. Discard a
zero initial residual, for which the near estimate is trivial.
At finite precision all conditional densities are positive and
$R(t)>0$. Then
$$
 R'(t)=-E\|\operatorname{Cov}_t(f,S)\|^2,\qquad
 R(\beta)/R(0)=\exp[-\int_0^\beta c_f(t)\,dt].               \tag{2}
$$
Indeed, differentiating the posterior quotient in $z$ gives the
covariance. The process $E_t f$ is a martingale with that gradient
as its Brownian coefficient. Equivalently its innovation is driven
by $dZ_t-E_t S\,dt$, a continuous martingale in the observation
filtration with identity quadratic variation rate. Itô isometry
and total variance give (2), first for bounded inputs and then by
$L^2$ approximation since $S$ is bounded at fixed lattice size.

By conditional independence and projection,
$$
 E\operatorname{Var}(f\mid P,[Y])\ \ge\ R(\beta).
$$
The retained variance fraction on a step is therefore at most
$1-\exp(-\int c_f)$. For a stationary reversible step with
$l=r$ and no pin the two posteriors at the endpoint are identical.
In this special case $R(\beta)=\langle f,(1-P_{\rm step})f\rangle$
with $P_{\rm step}$ the ground-state transition. For an eigenmode
of eigenvalue $e^{-m}$ the integral is exactly $-\log(1-e^{-m})$.
The actual retained fraction on that mode is $e^{-2m}$. Thus
estimating the exact integral on an unknown slow eigenfunction
by assuming the answer would give no new information.

## 2. A test that does not use the incoming word

Project **before** taking a covariance norm. Define
$$
 \chi(P,z,t)=\|\operatorname{Cov}_t(E_t[S\mid [X]])\|_{\rm op}.
$$
For every unit vector use conditional Cauchy–Schwarz against the
corresponding projection of this conditional mean. Taking the
supremum gives
$\|\operatorname{Cov}_t(f,S)\|^2\le\chi\operatorname{Var}_t f$.
A worst-case bound on $\chi$ is unnecessary. Given $P,Z_t$ draw
two independent posterior samples with first orbits $U,U'$.
Set
$$
 L(t)=\operatorname*{ess\,sup}_{P,U,U'}
              E[\chi(P,Z_t,t)\mid P,U,U'] .
$$
This keeps an average over the noisy observation. The identity
$2\operatorname{Var}_t f=E_t|f(P,U)-f(P,U')|^2$ now gives
$c_f(t)\le L(t)$, uniformly in the word. The same estimate can
use a smaller comparison constant for the weighted pair quadratic
form if exceptional pairs cause a problem.

For step $j$ put $I_j=\int_0^\beta L_j(t)\,dt$. One sufficient
**open** target at fixed physical stride $b$ is
$$
                 \sum_{j=1}^{b/a} e^{-I_j}\ge c>0.           \tag{3}
$$
Indeed the product of variance contractions is at most $e^{-c}$.
For instance $I_j\le \log(1/a)+C$ on a fixed positive fraction
of steps suffices, in a fixed length unit. For the raw-word
version of (10) in [the bridge argument](bridge.md), a separate
far recovery estimate is still needed. The advantage over a
Poincaré inequality is that the test involves ordinary conditional
covariances of link coordinates. There is no guarantee this
stronger, uniform test holds. Global sectors or exceptional
replica pairs could spoil it.

**Massless check.** For a scalar stationary Gaussian pair with
correlation $r=e^{-h}$ and variance $v=r/(\beta(1-r^2))$, (1)
still separates at $\beta$ with extra single-site quadratic
terms. The orbit is trivial in the sense that $[X]=X$. The
conditional covariance with $S$ is
$u=v(1+r)/(1+2tv(1+r))$ and the conditional variance of $X$ is
$(u+v(1-r))/2$. Thus $L=2u^2/(u+v(1-r))$ is deterministic and
attained by the linear mode. Its integral is $-\log(1-r)$.
For $h=a\omega$ the sum in (3) tends to $b\omega$. No uniform
positive lower bound survives arbitrarily soft modes.

## 3. Why a worst-case unprojected susceptibility fails

There is a concrete obstruction even on the stationary interacting
[open boxes](open-box.md). Let $G=SU(2)$, $n$ fixed, let $P$
be absent, and define
$$
 L_{\rm bad}(t)=\operatorname*{ess\,sup}_{z}
                      \|\operatorname{Cov}_t(S)\|_{\rm op}.
$$
Then
$$
 \liminf_{\beta\to\infty}\frac1\beta
      \int_0^\beta L_{\rm bad}(t)\,dt\ \ge\ n^3+n^2+n+1.           \tag{4}
$$
By comparison the maximal **exact** integrated cost in (2) in
the physical space tends to $-\log(1-e^{-2\omega_n})$, of
order $\log n$ at large $n$. These are successive limits.

**Proof.** Fix $t=\alpha\beta$, $0<\alpha<1$, and a fixed
observation $z$. At $z=0$ the posterior concentrates as
$\beta\to\infty$ on $X=Y$ with every spatial plaquette flat.
To see this, use unnormalized electric weight
$\exp[-\beta\|x-y\|^2/2]$ and $l=r=M\psi$ with $\psi$ the
normalized positive ground vector. The normalizing integral at
reduced electric coupling is at least the original top eigenvalue.
At fixed graph that eigenvalue is at least an inverse power of
$\beta$ by the Rayleigh test on the normalized indicator of all
links in balls of radius $\beta^{-1/2}$ around identity. This
test is legitimate on the full link transfer because its positive
ground vector is invariant by uniqueness. Off any neighborhood
of the specified set the combined action costs at least
$c_{\alpha,n}\beta$ and $\|\psi\|_1\le1$. The set itself is one
simultaneous vertex gauge orbit by simple connectivity. Hence
the limit is the unique invariant probability on it. A fixed
$z$ tilts this limit by $\exp(\langle z,S\rangle)$, by continuity.

Split the vertices $(i,j,k)$ into two connected pieces. Give
the plane $j=0$ to the first and $j=n$ to the second. In the
intervening layers give even $i$ to the first and odd $i$ to the
second. Each strip attaches to its piece's plane. There are
$M=n(n-1)(n+1)+(n+1)^2=n^3+n^2+n+1$ crossing edges, counting
first the changes in $i$ and then those in $j$. A straight
split instead gives $(n+1)^2$ crossing edges.

Set $z_e=A\,1_G$ on internal edges and zero on crossing edges.
In the limiting flat orbit write $x_{uw}=g_u g_w^{-1}$ using
independent Haar frames. The tilt factorizes over the two pieces.
As $A\to\infty$ the frames become constant within each piece by
concentration on the maximizing set, with independent Haar
constants by symmetry. Thus the crossing entries of $S$ equal
twice **one** Haar quaternion or twice its inverse, with identical
scalar parts. In the unit direction averaging their scalar
coordinates with coefficient $1/\sqrt M$, the variance is $M$
since a Haar scalar coordinate has variance $1/4$. This has
optimal volume order by $\|S\|^2\le12n(n+1)^2$.
At finite parameters
all fields have neighborhoods of positive probability and the
posterior covariance is continuous. Taking the supremum first,
then $\beta\to\infty$ and then $A\to\infty$, gives the pointwise
liminf in $\alpha$. Apply Fatou to obtain (4).

This particular large response disappears under projection.
For fixed $z,\alpha,n$, the conditional mean of $S$ given the
**joint** orbit of $(X,Y)$ is its simultaneous Haar average
weighted by $\exp(\langle z,S\rangle)$ and divided by the
average weight. This is a continuous function of the pair,
constant on the limiting orbit. Its variance tends to zero.
Conditioning further down to $[X]$ can only decrease variance.
Thus $\chi\to0$ at these fixed observations even though the
unprojected covariance can be large. This says nothing uniform
about typical $z$ growing with $\beta$. It singles out the
projection and the order of averaging as essential questions
for the test in §2.

## Checks and next discriminator

[check_near.py](check_near.py) independently forms the rooted
electric Schur complement and curl matrices on six cubes,
compares every transverse eigenvalue to the product formula,
checks the isotropic one-square weak-coupling limit by character
quadrature, and integrates the soft Gaussian observation cost.
The one-square transverse eigenvalue is 4, also the lowest one
on a unit cube. The square is a separate graph.

The next measurement to justify analytically is the projected
response $\chi$ along **typical** tilted fields, with the second
posterior draw retained. A response concentrated on exceptional
external fields needs a weighted estimate. A response that
survives projection on typical fields is a candidate physical
slow mode. The fixed-field calculation alone cannot distinguish
the two.

### A first measurement at the final precision

[check_orbit.py](check_orbit.py) tests an interacting $SU(2)$
rotor. There is one conjugation orbit coordinate $x=\Re X$,
kinetic weight $e^{\beta X\cdot Y}$, and magnetic half weight
$M(X)=e^{\beta(x-1)/2}$. This single-link model with a trace
potential is different from the four-link Wilson square.
Use the stationary law and the raw input $f=x$. At $t=\beta$
write $D=\operatorname{Var}_t f$, and compare
$$
 \beta c_f(\beta),\qquad \frac{\beta E[D\chi]}{E D},\qquad
 \frac{\beta E[D\|\operatorname{Cov}_t S\|_{\rm op}]}{E D}.
$$
These are **input-weighted** averages. They do not bound the
essential supremum $L(t)$ from above.

| $\beta$ | Actual rate × $\beta$ | Projected bound × $\beta$ | Raw bound × $\beta$ |
|---:|---:|---:|---:|
| 16 | .155914 | .161421 | .552405 |
| 32 | .154321 | .160013 | .552642 |
| 64 | .153547 | .159329 | .552725 |
| 128 | .153165 | .158992 | .552758 |

For reproducibility the observation density at the endpoint is
proportional to
$e^{-\|z\|^2/(2\beta)}(\int M(X)\psi(X)e^{z\cdot X}dX)^2$.
Resolve $z$ into scalar and imaginary parts. Given $x$, the
imaginary direction of $X$ has spherical density proportional to
$e^{a\cos\theta}$ with $a=|\Im z|\sqrt{1-x^2}$. Its mean along
the field is $\coth a-1/a$. This gives the projected covariance
using only a two-by-two matrix. The two perpendicular variances
of the direction equal $(\coth a-1/a)/a$. Restoring directional
fluctuations and adding the independent second copy gives the raw
bound. The code integrates the whole observation law numerically
with radial and scalar tails truncated ten noise standard
deviations beyond possible mean coordinates. It checks the
averaged residual against the transfer Dirichlet form and
compares quadrature orders 120 and 180. This is numerical
evidence at one precision, without interval enclosures.
It leaves the integrated and large-volume questions open.
