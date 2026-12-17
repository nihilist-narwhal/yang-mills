# E24. One error budget for all the unobserved modes

[Periodic pairing](E21-pairing.md) · [Gaussian cube](E23-cube.md) · [Exact arithmetic](check_detector_tail.js)

**Point of the test.** The lowest excitation can be easy to see
while many individually faint modes together spoil the purity bound.
Here is a sufficient test for a chosen set of measurements on the
entire periodic experiment. The comparison holds on an interacting
lattice. The volume-independent tail estimate in §3 is established
only in the free spatial cube's fixed-size weak-coupling limit.

## 1. A transfer trace controls the missing pairing information

Let $K=T^{s/2}/\sqrt{\operatorname{Tr}T^s}$ for a real symmetric
nonnegative transfer kernel with even time $s$, and $\rho=K^*K$.
The joint density of opposite slices is $J(x,y)=K(x,y)^2$.
Work with densities relative to a product of probability reference
measures on the two slices. The far measurement is $t=L(y)$.
Let $P$ on the far amplitude space project onto functions of $t$.
Define
$$
 \tau=\operatorname{Tr}((I-P)\rho)=\|K(I-P)\|_{\rm HS}^2 .
$$
The far reference can be freely chosen by changing the density
and using the corresponding square-root Jacobian on amplitudes.
Thus in original coordinates $P$ can project onto functions of $t$
times the square root of a known positive reference density.
A good choice absorbs the common, uninformative shape of a vacuum.

Keep both near slices. Let $\Delta$ be one minus the Hellinger
affinity of the true and swapped pairing laws and $\Delta_L$ the
same quantity measured on the reduced records. Then
$$
 \boxed{\sqrt{\Delta_L}\le\sqrt{\Delta}
 \le\sqrt{\Delta_L}+2\sqrt{1-(1-\tau)^2}
 \le\sqrt{\Delta_L}+2\sqrt{2\tau}.}
$$

**Proof.** The positive square-root amplitude of the first matching
is $a=K(x,y)K(z,v)$, of norm one. Its projection on the recorded
variables has squared norm $(1-\tau)^2$. On each record fiber its
projected value $g=E[a\mid\mathrm{record}]$ lies between zero
and the root amplitude of the observed law
$h=\sqrt{E[a^2\mid\mathrm{record}]}$. Here expectations use the
product reference. For the lifted $h$,
$\langle a,h\rangle=\int gh\ge\int g^2=(1-\tau)^2$. Thus the
Hellinger distance between $a^2$ and the lifted observed law is at
most $\sqrt{1-(1-\tau)^2}$. The exchanged assignment obeys the
same estimate. Apply the triangle inequality. The other direction
is data processing.

For E21 a sufficient scalar target is
$\sqrt{\Delta_L}+2\sqrt{2\tau}\le\sqrt{.019}$.
An estimate of the first term alone cannot establish this bound.

## 2. What to measure without knowing the ground vector

Take as reference the true **periodic** far marginal
$\mu(dy)=\rho(y,y)\,dy$, where the diagonal uses the original
kernel and $dy$ is the original reference. Disintegrate $\mu$
over the selected measurement. Then the same tail is
$$
 \tau=E_{t}\ E_{y,y'\ {\rm iid}\mid t}
 \left[1-\int\sqrt{J(dx\mid y)\,J(dx\mid y')}\right].
$$
The integral denotes affinity with respect to any common dominating
measure. Indeed the normalized columns $K(\cdot,y)/\sqrt{\rho(y,y)}$
are unit vectors. Their mean squared distance to their conditional
mean equals one minus the mean inner product of two conditionally
independent draws. Equivalently the inner product is
$\rho(y,y')/\sqrt{\rho(y,y)\rho(y',y')}$.

In words, resample only what the far measurement forgot, holding
its reading fixed. Bound how much the prediction of the full near
slice changes on average. The entire residual lies in $[0,1]$.
If one chooses the smooth Gram scores of E23, the missing variables
include all higher harmonics and any invisible orientation data.
This identity uses the actual conditional law. Randomizing those
angles uniformly without checking that law can give a wrong answer.

### The thermal choice is within a factor of two

There is little to lose by using this reference even when an
excellent unknown vacuum reference exists. Work in the thermal
coordinates of this section. Given $t$, put $u_y=K(\cdot,y)/
\sqrt{\rho(y,y)}$ in original near coordinates and define
$A_t=E[|u_y\rangle\langle u_y|\mid t]$. It has trace one. A different
positive reference on the far slice retains one unit amplitude
direction per fiber, with squared retained norm at most
$\lambda_{\max}(A_t)$ per unit thermal mass. Indeed for a conditional
unit weight $h(y)$ this norm is $\|E[h(y)u_y\mid t]\|^2$, bounded
by the largest eigenvalue by duality and Cauchy–Schwarz. The marginal
weight assigned to $t$ by the reference cancels upon normalization
of the direction. Independent conditional draws satisfy
$0\le\langle u_y,u_{y'}\rangle\le1$. Thus
$
 1-\|E[u_y\mid t]\|^2
 \le 1-\operatorname{Tr}(A_t^2)
 \le 2(1-\lambda_{\max}(A_t)).
$
After averaging, $\tau_{\rm thermal}\le 2\tau_{\rm ref}$ for **any**
such reference, including the vacuum. Positivity of the original
kernel matters in the first inequality. This comparison concerns
the projection error, not the optimal classifier's error.

## 3. A volume-independent certificate in the Gaussian cube

Use the vacuum probability reference of E23. Retain all color
vectors in spatial modes with $\max k_i\le K_0$, modulo simultaneous
proper rotations. A record can consist of their Gram matrix and
oriented triple products. A Gram matrix alone may miss a reflection
for higher shells. Equivalently use a frame made from the first
two linearly independent vectors off a null set. On invariant
functions conditioning on this record is exactly projection onto
the vacuum in every omitted mode. Indeed averaging over the
independent high Gaussian vectors yields an invariant function of
the low ones.

Let $Z_{\rm low}$ and $Z_{\rm full}$ be singlet traces with vacuum
energy removed. Then $1-\tau=Z_{\rm low}/Z_{\rm full}$. In the SO(3)
integral of E23 all character **generating functions** are positive.
Each omitted factor is at most its identity value $(1-t_k)^{-3}$
per spatial mode. Therefore
$$
 \tau\le 3\sum_{\max k_i>K_0}\frac{(p-1)t_k}{1-t_k},
 \qquad t_k=e^{-s\omega(\lambda_k)} .
$$
In detail, $Z_{\rm full}/Z_{\rm low}$ is bounded by the product
of these identity values, and $1-e^{-x}\le x$.
This handles every particle number in the omitted modes at once.

For $s/m\ge1/2$, $\sin(\pi k_i/(2m))\ge k_i/m$ gives
$\sqrt{\lambda_k}\ge2|k|/m$. On $[0,12]$ one has
$\omega(\lambda)\ge(3/4)\sqrt\lambda$, by monotonicity of
$\operatorname{asinh}(u)/u$ and
$\operatorname{asinh}(\sqrt3)/\sqrt3>3/4$. Thus
$t_k\le .48^{\max k_i}$ since $e^{-3/4}<.48$.
In the strict fixed-aspect size limit $c\ge1/2$ one may use
$.21^{\max k_i}$ from $e^{-\pi/2}<.21$.

There are at most $6(l+1)^2$ spatial modes at maximum index $l$.
For either base $r$ above sum the geometric majorant
$$
 \tau\le \frac{18(K_0+2)^2r^{K_0+1}}
 {(1-r^{K_0+1})[1-r((K_0+3)/(K_0+2))^2]} .
$$
[Integer check](check_detector_tail.js) of two conservative choices:

| Scope in the Gaussian experiment | $K_0$ | $\tau$ below | Error added to $\sqrt{\Delta_L}$ below |
|---|---:|---:|---:|
| Every size, $s/m\ge1/2$ | 48 | $2.2\,10^{-11}$ | $1.4\,10^{-5}$ |
| Limiting mode sum, $c\ge1/2$ | 20 | $6.7\,10^{-11}$ | $2.4\,10^{-5}$ |

The number of retained modes is bounded independently of the mesh
size, though the constants are large. These estimates hold for the
limiting Gaussian system in E23, with the vacuum reference of this
section. They do not use the thermal reference of §2. Nor do they
make the full defect small. At $c=1/2$ this control actually has
too **large** a defect. Completeness and decay are separate tests.

## 4. Interacting target

Test the conditional identity in §2 on a periodic interacting system
with the modes and global holonomies retained together. Record
$\Delta_L$ and $\tau$ separately and repeat at fixed physical size.
An upper bound on $\tau$ uniform in refinement would justify replacing
the entire unseen part of the matching experiment by a controlled error.
Whether this holds in the needed regime, and whether $\Delta_L$ itself
is sufficiently small there, remain open.
