# E27. Counting low states after removing all winding signs

[Trace asymptotic](E25-periodic.md) · [Center barrier](E26-barrier.md) · [Proof map](proof-map.md)

Take a fixed periodic spatial SU(2) Wilson cube of volume $V=L^3$.
Count gauge-invariant eigenstates with multiplicity within a specified
electric center sector $\chi$, including the neutral one. Define
$\epsilon_j=-\log(\lambda_j/\lambda_*)$ relative to the **global**
ground eigenvalue. For every fixed threshold $E>0$,
$$
 \boxed{
 \lim_{\beta\to\infty}
 \frac{\#\{j\in\chi:\epsilon_j\le E\}}{\beta^{3/2}\log\beta}
 =\frac{V^{3/2}}{128\sqrt{2\pi}\,\Gamma(11/2)}
 \sum_{\mathbf n\ge0}
 \left(E-\sum_{k\ne0}\sum_{r=1}^6 n_{kr}E_k\right)_+^{9/2}.}
$$
Here $E_k=2\operatorname{arsinh}\sqrt{\sum_i\sin^2(\pi k_i/L)}$
and $\mathbf n$ is a nonnegative integer array indexed by the
nonzero momenta and six copies. Only finitely many terms contribute.
The formula describes an integrated density. It does not assert an
individual oscillator label for each eigenstate.

In particular **the neutral spectrum alone has a diverging number
of states below every fixed positive energy**. Below the first
nonzero momentum threshold the profile is exactly proportional
to $E^{9/2}$. The full gap obstruction in E26 from distinct winding
signs thus coexists with low excitations within one sector.
The count gives no rate for an individual neutral splitting or
uniformity at a shrinking threshold.

## Derivation

Normalize the kinetic convolution as in E26. At each time step
the physical transfer trace removes exactly $b_\beta^{3V}$
from the unnormalized path integral by temporal gauge projection.
The four-dimensional Laplacian determinant in E25 is
$$
 Q_s=s^2 e^{s\sum_{k\ne0}E_k}
       \prod_{k\ne0}(1-e^{-sE_k})^2.
$$
Let $h_0=3\sum_{k\ne0}E_k$ and $M_\beta=\beta^{3/2}\log\beta$.
For every fixed positive even integer $s$, E25 (5) yields
$$
 \frac{\operatorname{Tr} T^s}{M_\beta}
 \longrightarrow
 \frac{V^{3/2}}{16\sqrt{2\pi}}\,
 e^{-s h_0}s^{-9/2}\prod_{k\ne0}(1-e^{-sE_k})^{-6}.              \tag{1}
$$
The constant uses $[(2\pi)^{3/2}/(2\pi^2)]^{-3}/(8\pi^2)$.
Projection to any one sector multiplies this limit by $1/8$.

We need to locate the actual top of the spectrum before normalizing
(1). E26 (4) gives $\liminf\lambda_*\ge e^{-h_0}$. For the upper
bound repeat the localization in E26 §4 on the entire product. For
fixed $L$ any center with all plaquette defects at most $10\delta$
is within $o(1)$ of the compact flat set, by compactness and
continuity. This suffices in the derivative comparison without any
rate. Every flat $q$ satisfies $h(q)\ge h_0$ by E26 §3. All other
charts have vanishing norm, and the relative localization loss
tends to zero. Thus $\lambda_*\to e^{-h_0}$.

Divide (1) in sector $\chi$ by $\lambda_*^s$. The resulting limit
is the Laplace transform at $s$ of the measure with the displayed
cumulative count, by the gamma integral and geometric series.
To justify inversion with only **even integer** times, place mass
$M_\beta^{-1}e^{-2\epsilon_j}$ at $x=e^{-2\epsilon_j}\in[0,1]$.
All moments, including mass, converge by $s=2,4,\ldots$ to those
of the corresponding weighted pushforward of the proposed measure.
Polynomial approximation gives weak convergence on the compact
interval. On $[e^{-2E},1]$ undo the weight by $1/x$. The limiting
measure has no atom at the boundary. This proves the count.

## What this changes

A finite number of exactly degenerate topological sectors could
be handled by changing a purity test to allow an eight-dimensional
top space. Here that repair alone fails even in one fixed spatial
box. The time and spatial scales must change with the coupling.
For the mass gap one needs the opposite order of control, at
physical volumes growing past the short-distance regime and with
a constructed continuum theory.
