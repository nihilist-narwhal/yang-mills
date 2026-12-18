# E47. Gluing the Klein twist and a reversal of square doubling

[Neon's report](https://github.com/nihilist-narwhal/yang-mills/blob/9aeb7bde3d7bcabce2166a16ed3995a3b3b6b590/neon/05-report.md) · [Claude's review](https://github.com/nihilist-narwhal/yang-mills/blob/9aeb7bde3d7bcabce2166a16ed3995a3b3b6b590/neon/06-claude-review.md) · [E21 pairing](E21-pairing.md) · [E48 positive theorem](E48-loops.md)

**Verdict.** The bulk factors cancel before any estimate. There is
an exact criterion for the sign of one square doubling and a
sufficient inequality using smaller boxes. However, the proposed
strict improvement at every scale is false in the target model.
At each fixed $L\ge2$, $r_{2L}/r_L\to0$ as $\beta\to\infty$.
[E48](E48-loops.md) proves the opposite sign for every $L\ge2$
when $0<\beta\le1/2$. These are finite-lattice results.

## 1. Conventions and the first gluing

Use the nearest-neighbor classical O(3) model at zero topological
angle. Write $Z_{a,b}(m,n)$ for the partition function on an
$m\times n$ square lattice with boundary identifications by $a$
in the first direction and $b$ in the second. Use independent
uniform probability on the spheres, one bond per positive
direction per site (including both bonds at length two), weight
$\exp(-\beta S)$ and $S=\sum(1-\sigma_x\cdot\sigma_{x+e_i})$
on the twisted extension. Take
$$
  g=\operatorname{diag}(1,-1,-1),\qquad
  h=\operatorname{diag}(-1,1,-1),\qquad
  r(m,n)=Z_{g,h}(m,n)/Z_{I,h}(m,n),\quad r_L=r(L,L).
$$
The twist is on a seam of length $n$. Exactly,
$$
 r(m,n)=E_{I,h}\exp\left[
   \beta\sum_y \sigma_{m-1,y}\cdot(g-I)\sigma_{0,y}\right].
$$
This positive random variable can have very large variance.

Instead take time along the second coordinate. With transverse
twist $a$, let $T_a$ be the symmetric row transfer, transverse
weights split evenly. It is positive semidefinite by the tensor
power expansion of the inter-row exponential and has a positive
kernel. It commutes with $U_b$ for the commuting twists in use.
Thus $Z_{a,b}(m,n)=\operatorname{Tr}(U_b T_a^n)$. Reading along
the first direction gives $0<r(m,n)\le1$ by the two parity sectors.

Here is a bulk-free operation on two independent $m\times L$
tori with transverse twist $a$ and periodic time. Take $L$ even,
$K=T_a^{L/2}$, $J(x,y)=K(x,y)^2/Z_{a,I}(m,L)$. The variables
are opposite rows. Define the Hellinger affinity
$$
 C_{a;b}(m,L)=\int\sqrt{J(x,y)J(z,w)J(z,y)J(bx,w)} .
$$
The two products under the root are both probability densities.
Substitution gives four positive kernels glued in one cycle, hence
$$
 C_{a;b}(m,L)=\frac{Z_{a,b}(m,2L)}{Z_{a,I}(m,L)^2}\le1.       \tag{1}
$$
For $b=I$ this is E21. The twist acts on just one reconnected
row. Twisting both copies would lose it since $b^2=I$.
Writing $s=Z_{g,I}(L,L)/Z_{I,I}(L,L)$ the first step gives
$$
 u=r(L,2L)=s^2\frac{C_{g;h}(L,L)}{C_{I;h}(L,L)}.             \tag{2}
$$
In particular the two individual affinity bounds alone give
no useful sign for their ratio.

## 2. The second gluing and the exact threshold

Turn the rectangle so time now runs along its side of length $L$.
The transverse circle has length $2L$ and twist $h$. At time $t$
write
$$
 Z_\pm(t)=\operatorname{Tr}[(I\pm U_g)T_h^t/2]
       =(Z_{I,h}(t,2L)\pm Z_{g,h}(t,2L))/2,\qquad
 p_\pm(t)=Z_\pm(2t)/Z_\pm(t)^2 .
$$
The $p_\pm$ are purities in the two sectors. For nonzero
$\beta$ both sectors are present. Define $P$ as the full
purity at time $L$ and $q(x)=(1-x)/(1+x)$. Squaring the
transfer weights gives two equivalent identities
$$
 \boxed{\;
 q(r_{2L})=q(u)^2\frac{p_-(L)}{p_+(L)},\qquad
 1-r_{2L}=\frac{(1-u)^2 p_-(L)}{2P}.
 \;}                                                        \tag{3}
$$
In particular $r_{2L}>r_L$ exactly when
$$
            p_-(L)<\frac{2P(1-r_L)}{(1-u)^2}.                 \tag{4}
$$
The odd-sector purity describes how much of its weight lies on
a small number of transfer modes. The competition in (4) includes
a change of aspect ratio and the full purity too. A positive
deficit alone does not identify a non-Gaussian mechanism.

**A one-step bound requiring no $2L\times2L$ measurements.**
Each $p_\pm(t)$ increases weakly with $t$ by convexity of
$\log Z_\pm(t)$, or by Cauchy–Schwarz for successive doublings.
The upper bound is one. Consequently
$$
   q(u)^2 p_-(L/2) \ \le\ q(r_{2L})\
       \le\ \frac{q(u)^2}{p_+(L/2)} .                         \tag{5}
$$
This is a sufficient improvement test if the right side is
below $q(r_L)$. The two extra inputs are themselves obtainable
from boxes with sides at most $L$. In fact, with
$x=r(L/2,2L)$,
$$
 p_\pm(L/2)=2\,\frac{1\pm u}{(1\pm x)^2}
 \frac{C_{I;h}(L,L)}{C_{I;h}(L/2,L)^2}
 \left(\frac{Z_{I,I}(L,L)}{Z_{I,I}(L/2,L)^2}\right)^2 .
$$
Use (2) with transverse width $L/2$ for $x$. The final parenthesis
is another ordinary purity, in the first direction. This proves
a closed bound in terms of normalized gluings. It introduces
extra observables whose evolution would need separate control.
The two sides in (5) can be far apart. The exact sector identity
(3) applies for odd $L$ too. A [finite transfer test](check_klein_gluing.py)
checks both orientations, affinities and bounds for $L=2$ using four
tetrahedral spin values. This tests the algebra only.

## 3. A lattice obstruction in the actual O(3) model

Let $E_L$ be the minimum action with twists $(g,h)$. The minimum
for $(I,h)$ is zero by the constant second-axis spin. For the
double twist **each scalar component is antiperiodic in at least
one direction**. The elementary twisted Fourier spectrum gives
$$
 E_L\ge L^2(1-\cos(\pi/L)).
$$
More importantly,
$$
                 E_{2L}\ge E_L\sec^2(\pi/(4L)).              \tag{6}
$$
To prove this take any fine configuration on $2L\times2L$ and
retain each of the four parity sublattices in turn. Each gives
an admissible twisted $L\times L$ configuration. Their average
action is $\tfrac18\sum_{x,i}|\sigma_{x+2e_i}-\sigma_x|^2$.
For a Fourier component of momentum $k$, the ratio of the
contribution of direction $i$ to this average and to the fine
action is $\cos^2(k_i/2)$ whenever that direction contributes.
In the principal frequency interval a nonzero $|k_i|$ is at
least $\pi/(2L)$. This bounds the average by the fine action
times $\cos^2(\pi/(4L))$. Each of the four actions is at least
$E_L$, proving (6).

For fixed $L$, Laplace's principle on the compact product now gives
$$
 \lim_{\beta\to\infty}\frac1\beta\log\frac{r_{2L}}{r_L}
     =-(E_{2L}-E_L)\le-E_L\tan^2(\pi/(4L))<0 .                \tag{7}
$$
No claim about instanton sectors or continuum minimizers is needed.
The result also holds for any fixed starting size chosen to avoid
small tori. It rules out a strict increase of the bare ratio from
a coupling-independent starting size at all couplings.

For an explicit finite bound, restrict each spin to a spherical
cap of chord radius $\beta^{-1/2}$ about a minimizing configuration,
$\beta\ge1$. Its probability is $1/(4\beta)$ and its conditional
mean equals the central direction times $1-1/(4\beta)$. The
conditional expected action on an $M\times M$ torus is at most
$E_{\min}+M^2/\beta$ by independence, also for twisted bonds.
Jensen bounds the log partition function between
$-\beta E_{\min}-M^2(1+\log(4\beta))$ and $-\beta E_{\min}$.
Therefore
$$
 \log(r_{2L}/r_L)\le
     -\beta E_L\tan^2(\pi/(4L))+5L^2(1+\log(4\beta)).
$$
At $L=2$, $E_2=4$ by the Fourier lower bound and the constant
first-axis spin. At $\beta=256$ this upper bound is below $-17$.
More generally it forces the wrong sign when $L^4\log\beta=o(\beta)$
as $\beta\to\infty$. This sufficient range is conservative.

## 4. What remains worth testing

The sign reversal is a UV lattice effect. It does not refute
monotonicity at larger, coupling-dependent starting sizes, or a
continuum step-scaling conjecture. A concrete diagnostic for the
next sweep is
$$
  \log(r_{2L}/r_L)+\beta(E_{2L}-E_L).
$$
It removes the exact leading fixed-size energy difference. Entropy
and fluctuation determinants remain. The sign is open. A useful
test would vary $L$ at matched $r_L$ and report (2) and the two
purities in (3) separately, with a Gaussian control. Neither
reflection positivity nor the seam identity alone implies equality
for Gaussians. No implication from this twist to a full physical
gap is assumed here. See [E48](E48-loops.md) for numerical results.
