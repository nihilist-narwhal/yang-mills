# E42. When a symmetric pair detects a false barrier

[Claude's experiment](https://github.com/nihilist-narwhal/yang-mills/blob/acdb1e6f713974574459d0a3ed127413321bc3a6/independent/09-e41-barriers-and-the-hamiltonian-limit.md) · [E41 pair criterion](E41-rotor.md) · [E43 repair](E43-refresh.md) · [Checks](check_pair_barrier.py)

**Result.** The double-well rotor in independent note 09 has an
exponentially lossy pair criterion at fixed kinetic coupling as the
well depth grows. At fixed smooth potential, refining Wilson time
restores the exact leading gap on the circle and on any fixed
finite SU(2) link graph. But for defining SU($N$) Wilson kinetics
with $N\ge5$, even the fixed-graph assertion fails. A pair can
detect an exponentially rare local maximum in the relative link.
The transfer gap itself has the usual Hamiltonian limit.

## 1. Coarse time, deep wells

Keep $\beta>0$ fixed and take $V(x)=\gamma\cos(2x)$ on the circle,
$T=e^{-V/2} K e^{-V/2}$, $K(x,y)=e^{\beta\cos(x-y)}$.
Passing to $L^2(\mu_\gamma)$ with $\mu_\gamma\propto e^{-V}dx$
turns $T$ up to a scalar into the integral operator of $K$.
The normalized positive top function there is bounded above and
away from zero uniformly in $\gamma$, since the ratio of its
largest to its smallest value is at most $e^{2\beta}$ by its
integral equation. Thus the stationary pair law is comparable
to $\mu_\gamma\otimes\mu_\gamma$ with constants depending on $\beta$.

Map each angle to the nearer of the two minima $\pm\pi/2$.
Replacing both arguments of $K$ by their images gives a rank-two
operator at Hilbert–Schmidt distance $o(1)$ as $\gamma\to\infty$
by concentration. Each cell has measure $1/2$. The two eigenvalues
of the replacement are $\cosh\beta$ and $\sinh\beta$. Consequently
$$
               m\longrightarrow-\log\tanh\beta>0 .
$$
For $0<\delta<\pi/4$ choose a smooth periodic function equal to
opposite unit signs on the two wells, changing only within
$\delta$ of $0,\pi$. Sum it over the two endpoints. The variance
stays bounded below by comparison with the product. The gradient
energy is at most
$C_{\beta,\delta}\sqrt\gamma\,e^{-(1+\cos(2\delta))\gamma}$,
using the width $\gamma^{-1/2}$ of a well in the normalization.
In particular $\limsup\gamma^{-1}\log\lambda_+\le-2$.
This proves failure of a universal reverse to E41. It does not
decide the rates when $\gamma$ and $\beta$ grow together.

## 2. Fixed graph, Wilson time refinement

Let $M=G^L$ be a fixed finite product of compact connected group
links with product bi-invariant metric. Use E35's faithful
representation and normalization $\ell$ (the circle is also
allowed). Assume the representation induces $\ell$ times the
metric. Write $C(g)=\operatorname{Re}\operatorname{tr}R(g)/N$,
$U=X^{-1}Y$ linkwise. For fixed $k>0$ use
$$
 h\downarrow0,\quad B=\ell\beta_t=k/h,\qquad
 Q_h(X,dY)=Z_h^{-1}\exp\!\left[\beta_t\sum_i(C(U_i)-1)\right]dY,
 \qquad T_h=e^{-hV/2}Q_he^{-hV/2}.
$$
Here $V$ is fixed, real and smooth. Allow a compact symmetry group
preserving $V$, the metric and $Q_h$, including the vertex gauge
group. Assume nonconstant invariant slice functions exist.
Use the physical transfer restricted to invariants, and the
corresponding simultaneous invariance on pairs.

Let $\psi$ be the normalized positive ground state of
$\mathcal H=-\Delta/(2k)+V$ and $E>0$ its first excitation energy
above the ground in the invariant space. Write $\kappa$ for the
gradient Poincaré constant of $\psi^2 dX$ on invariant functions.
The ground-state transform gives $\kappa=2kE$ by integration
by parts. We will use
$$
 \frac{m_h}{h}\longrightarrow E,\qquad
 \psi_h\longrightarrow\psi\ \text{uniformly},\qquad
 B(e^{m_h}-1)\longrightarrow\kappa/2 ,                       \tag{1}
$$
where $\psi_h$ denotes the normalized positive transfer ground
vector. The pair law has density proportional to
$l_h(X)l_h(Y)$ relative to $dX\,Q_h(X,dY)$, with
$l_h=e^{-hV/2}\psi_h$. This is uniformly comparable to the
reference law by (1). In particular the marginal Poincaré
constant $\kappa_h$ converges to $\kappa$ by comparison of
energies and variances using the uniform density ratios.

### Justification of (1)

Here are details to keep the small-time limit distinct from an
exchange of the spectral supremum with pointwise asymptotics.
On smooth functions $(I-T_h)/h\to\mathcal H$ uniformly. Indeed
the unique maximizing increment is the identity by faithfulness.
In exponential coordinates the kinetic exponent starts with
$-k|u|^2/(2h)$, is even, and the increments divided by $\sqrt h$
converge in moments to $N(0,k^{-1}I)$ by Laplace expansion.
The local volume density is even. This gives the asserted
generator by Taylor expansion.

For a fixed sufficiently small $c>0$ the normalized kinetic
density dominates $b$ times the heat kernel of $e^{ch\Delta}$
with $b>0$ independent of small $h$. Indeed its normalization
is comparable to $h^{\dim M/2}$ and the negative log of the
unnormalized density is at most $C_0 d(X,Y)^2/h$. Use the
Gaussian heat-kernel upper bound on a fixed compact manifold,
taking $c$ small. Thus
$I-Q_h\ge b(I-e^{ch\Delta})$ in forms. Also $0\le Q_h\le I$
by the exponential inner-product expansion and normalization,
and $\|Q_h-T_h\|=O(h)$.

Normalized vectors of bounded $(I-T_h)/h$ energy along $h\to0$
are precompact in $L^2$. Their squared mass above Laplace energy
$R$ is at most $C h/(1-e^{-chR})$ by the comparison, whose
limsup is $O(1/R)$. Min-max on smooth limiting eigenfunctions
gives the upper estimates for the lowest energies. For the lower
estimates take orthonormal low eigenvectors along a subsequence,
pass to strong limits and test the eigen-equations against smooth
functions using the generator convergence. The limits are
orthonormal eigenvectors, so min-max gives convergence with
multiplicities. This works in the invariant subspace by averaging
test functions. Simplicity and positivity fix the ground vector.
Taking the log ratio gives the first assertion of (1).

To upgrade the top vector convergence, take $j=\lceil1/h\rceil$.
The norm $\|Q_h^j\|_{2\to\infty}$ stays bounded. Its square equals
$\operatorname{Tr}Q_h^{2j}$ by homogeneity. The convolution commutes
with the bi-invariant Laplacian. On Laplace energy $\lambda\le1/h$
the eigenvalues are at most $1-b' h\lambda$ by the heat comparison,
giving a bounded heat trace after taking powers. Above $1/h$ they
are at most a fixed $\theta<1$, and the remaining trace is bounded
by $\theta^{2j-2}\operatorname{Tr}Q_h^2=O(\theta^{2j-2}h^{-\dim M/2})$.
Kernel domination by $e^{jh\|V\|_\infty} Q_h^j$ gives the same
norm control for $T_h^j$. For its top eigenvalue $\tau_h$,
$T_h\psi-\tau_h\psi=o(h)$ uniformly by generator and eigenvalue
convergence. Telescoping gives $T_h^j\psi-\tau_h^j\psi=o(1)$
uniformly since the intermediate sup norms stay bounded.
Apply $T_h^j$ to $\psi_h-\psi$ and use $\inf_h\tau_h^j>0$ for
small $h$. This proves uniform convergence.

## 3. The second peak on SU($N$)

For the defining representation let $z=e^{2\pi i/N}I$.
If $N\ge5$, $c_z=\cos(2\pi/N)>0$. In a traceless skew direction
$A$ the trace expansion gives
$$
              C(z e^A)=c_z-\frac{c_z}{2N}\|A\|_{\rm HS}^2
                          +O(\|A\|^3).
$$
Thus $z,z^{-1}$ are strict secondary maxima of $C$.
On one link take the sum of two smooth radial cutoffs of $U_i$
in small disjoint balls around these centers, equal to one
on smaller balls. Under endpoint exchange $U_i$ is inverted.
Under simultaneous vertex gauge transformations it is conjugated
at one site. The test is symmetric and gauge invariant.

Choose the annuli supporting its derivatives so that
$C\le c_z-2\delta$ there for some $\delta>0$. A still smaller
core has $C\ge c_z-\delta$. Its mass is a lower bound, up to a
constant, on the variance since the support probability tends
to zero. Both endpoint gradient norms are bounded and supported
on the annuli. By the uniform comparison in §2, factors from all
other links cancel. Hence
$$
             \lambda_+(h)\le C_1 e^{-\delta\beta_t},
 \qquad \frac{\lambda_+(h)}{B(e^{m_h}-1)}\longrightarrow0 .  \tag{2}
$$
This is a false slow mode of the pair gradient test on a fixed
graph. It does not create a slow Hamiltonian excitation.
The argument works even with $V=0$. It uses the Wilson kernel,
whose exponentially small tails can differ qualitatively from
those of a heat kernel. It gives no classification at $N=3,4$.

## 4. Audit of the numerical evidence

Independent note 08 checked E41 and treated E38–E40 as plausible,
with partial checks. E41 proves $\lambda_+\ge1/2$ on the plain
rotor, with equality in the limit. At finite $\beta>0$ the inequality
is strict. The infimum is attained by compact ellipticity. Equality
in a nonzero rotation sector would require $|k|=1$ and equal
partial derivatives, impossible for a periodic function since a
Fourier pair with equal indices has even total index. In sector
zero the interval mixture in E41 gives strict inequality for a
nonconstant smooth even reading since the density is strictly
decreasing on $(0,\pi)$ and the interval constants are strictly
smaller for $t<\pi$. E40's degree exponent is a lower bound.

I reran the note 09 script. Its main loop ends at $h=.05$. The
last two rows at $.025$ in the recorded output can be reproduced
by calling its anisotropic function separately at grid size 500.
I get ratios .94885 and .80231 for barrier heights 4 and 16.
A Fourier Hamiltonian diagonalization gives gaps .0616402 and
.000680558. The smallest scaled-barrier grid eigenvalues are
sensitive to numerical precision. At $g=.5,\beta=12$ the estimate
here was $9.21\cdot10^{-13}$ against the recorded
$8.17\cdot10^{-13}$. The analytic fixed-coupling argument in §1
does not depend on these tiny eigenvalues.

[Next](E43-refresh.md) proves the circle and SU(2) limit, gives
the compact heat-semigroup result, and repairs (2) for compact
group Wilson steps. All refinement results hold with the spatial
graph and potential fixed.
