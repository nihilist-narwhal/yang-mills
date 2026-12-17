# The time-dependent Wilson background and its separated-time sign

[Map](proof-map.md) · [Static calculation](holonomy.md) · [Physical readings](memory.md) · [Checks](check_response.py)

**Scope.** A Hessian and determinant computation for the SU(2)
Wilson action in background Feynman gauge. Only nonconstant
spatial Fourier modes are integrated. The time axis is infinite
after taking the Hessian at zero background at fixed spatial
side $L$. No uniform remainder for an interacting path integral
is asserted. The logarithm below reproduces the familiar one-loop
running. The useful diagnostic here is its sign at **separated
times**, which prevents using this background as a physical
slice reading without further terms.

## 1. Result and conventions

On the periodic spatial cube take
$U_1(t)=\exp(\mathbf k b_t/2)$, all other background links one.
The adjoint link angle is $b_t$ and its cycle angle is $L b_t$.
For each $p=2\pi k/L\ne0$ define
$$
 u=4\sin^2(p_1/2),\qquad d=4\sum_{i=1}^3\sin^2(p_i/2),
 \quad E=2\operatorname{arsinh}(\sqrt d/2),
 \quad a=d(4+d),\quad g=1/\sqrt a .
$$
Use the coefficient of $|\widehat b(\nu)|^2$ in the quadratic
action, i.e. **half** the Hessian, with a unitary temporal Fourier
transform. Write $s=4\sin^2(\nu/2)$. Subtract the coefficient
at zero frequency and divide by $s$, taking the continuous limit
at $s=0$. The classical result per spatial site is $\beta/8$.
For the determinant the result per site is $L^{-3}\sum_{p\ne0} W_p(s)$,
where
$$
 \begin{aligned}
 I_s&=\frac{(2+d)g}{a+s},\\
 B_p&=(1-u/4)\left(4+d-u/2-4u/a\right),\\
 W_p(s)&=-B_p I_s+\frac{\cos p_1}{4}g
                      -\frac{1+(u-d)g}{16}.                  \tag{1}
 \end{aligned}
$$

* $W_p(s)<0$ throughout $0\le s\le4$. Indeed $B_p\ge
  (1-u/4)(3+d/2)$, $I_s/g\ge1/(2+d)$ and $dg<1$.
  For positive $\cos p_1$ the first term more than offsets the
  second. For $u=4$ the last two are strictly negative.
* $W_p$ increases with $s$ unless $u=4$. The comparison obtained
  by keeping only two complex scalar polarizations with the
  shifted spatial Laplacian gives $4\sin^2(p_1)I_s/a\ge0$.
  Static determinant cancellation does not justify this scalar
  replacement when the background moves.
* With $K_p(\nu)=K_p(0)+s W_p(s)$ the **time Fourier coefficients**
  at $|n|\ge2$ are exactly
  $$
                  [K_p]_n=B_p e^{-2E|n|}\ge0.                 \tag{2}
  $$
  Indeed the nonlocal term is $B_p(2+d)g a/(a+s)$.
  The coefficients of $1/(a+s)$ are
  $e^{-2E|n|}/\sqrt{a(a+4)}$. The other terms have range one.
  After the sum over nonzero spatial modes the sign is strictly
  positive for $L\ge2$. [The physical comparison](memory.md)
  gives the opposite inequality for two types of slice action.

## 2. Derivation from the plaquette

Use left fluctuations $e^X U$ in imaginary quaternion coordinates.
Write the two components perpendicular to $\mathbf k$ as one
complex component. For an oriented square transport its four
signed variations to the starting vertex using the preceding
background links, including the inverse link when differentiating
a reversed edge. Call the charged variations $w_j$. When the
background plaquette is $\exp(\mathbf k\delta/2)$, its charged
quadratic form in twice the Wilson deficit is
$$
 \cos(\delta/2)|\sum_j w_j|^2+
     2\sin(\delta/2)\sum_{j<k}\operatorname{Im}(\bar w_j w_k).
$$
This follows by multiplying the four infinitesimal exponentials
through second order. The neutral component has only the cosine
term. Here $\delta=b_{t+1}-b_t$ on the $01$ plaquette and vanishes
on the other five orientations.

Let $D_i$ be the background covariant forward differences, with
spatial symbols $e^{i(p_i+b_t 1_{i=1})}-1$ for the charged field,
and ordinary forward time difference $D_0$. Add the gauge fixing
$|\sum D_i^* X_i|^2$ including time. The background ghost uses
$K=\sum D_i^*D_i$. The charged determinant contribution is
$\log\det M-2\log\det K$, where $M$ is the charged vector
operator. Two real colors give one complex bosonic determinant
and two ghost determinants in the momentum sum. The neutral
vector contributes $\tfrac12\log\det N$ and its ghost is
background independent. These specify the comparison completely.
At nonzero temporal frequency the background can be off shell.
No identification with a probability law for $b$ is assumed.

For clarity write $A=X_0$, $X=X_1$, $z=e^{i(p_1+b_t)}$.
The charged variations on the exceptional square in order are
$$
               A_t,\quad X_{t+1},\quad
         -z e^{i\delta} A_t,\quad -e^{i\delta}X_t .
$$
The two other vector components yield $K$ each and cancel the
charged ghosts. Their cross terms cancel by commuting the
corresponding differences. Put $X_t=e^{ib_t/2}Y_t$ and
$\bar b=(b_t+b_{t+1})/2$, $c=\cos(\delta/2)$. Expanding the
square and gauge fixing gives the following remaining entries.

* $A$ has the free temporal Laplacian plus spatial term
  $d-u+2c-2\cos(p_1+\bar b)$.
* $Y$ has $K$ plus diagonal corrections $(c-1)$ on **each**
  endpoint of the temporal bond, summed over bonds.
* The mixed term is twice the real part of
  $$
    \overline{A_t}\left[-4i\sin(\delta/4)e^{-ip_1/2}
          \cos((p_1+\bar b)/2)\right](Y_t+Y_{t+1}).
  $$

At zero background each free inverse has symbol
$G(t')=1/(d+4\sin^2(t'/2))$. Its mean is $g$ and its Fourier
coefficients are $g e^{-E|n|}$. Thus the mean of
$G(t')G(t'+\nu)$ is $I_s$. For a perturbation $M_0+M_1+M_2$
by degree, use $\operatorname{Tr}G M_2-
\tfrac12\operatorname{Tr}G M_1G M_1$. The following table gives
the contributions **after** subtracting the static coefficient
and dividing by $s$.

| Source | Contribution |
|---|---|
| Quadratic diagonal vertices of $A,Y$ | $-(2+\cos p_1)g/4$ |
| Pair of linear diagonal vertices | $4\sin^2(p_1)(I_0-I_s)/s+\sin^2(p_1)I_s/2$ |
| Pair of mixed vertices | $-(1-u/4)((4+d)I_s-g)$ |
| Neutral vector | $-(1+(u-d)g)/16$ |

For the first row use $\bar b^2$ with Fourier multiplier
$1-s/4$ and $2c-2=-\delta^2/4+O(\delta^4)$.
The linear vertices use $2\sin(p_1)\bar b$ and
$2\sin(p_1)b_t$. In the mixed row $|1+e^{it'}|^2=4+d-G(t')^{-1}$.
In the neutral row the curl variance on $01$ is the mean of
$(u+4\sin^2(t'/2))G(t')$, and the cosine contributes
$-\delta^2/8$ before the real determinant factor. Combining
rows with $(I_0-I_s)/s=I_s/a$ proves (1). On a finite time
circle the table holds with discrete frequency averages,
but this last simplification need not hold.

## 3. The same coefficient in scale and time

At small $r=|p|$, $B_p=4-p_1^2/r^2+O(r^2)$ and
$W_p(0)=-(4-p_1^2/r^2)/(4r^3)+O(1/r)$. Hence
$$
 \frac1{L^3}\sum_{p\ne0} W_p(0)
       =-\frac{11}{24\pi^2}\log L+O(1).
$$
On a centered ball the angular ratio averages to $1/3$ by
cubic symmetry. Replacing the radial sum by the integral outside
the first mesh cells costs $O(1)$ by integrating the mesh times
$O(r^{-4})$. The scalar replacement has slope $+1/(24\pi^2)$.
Multiplying the full slope by eight gives the one-loop shift
of the Wilson $\beta$ in this convention. Extrapolating it to
a vanishing total stiffness lies outside this calculation.

Taking $L\to\infty$ first and then $n\to\infty$, (2) gives
$$
 \lim_{n\to\infty} n^3\lim_{L\to\infty}
 \frac1{L^3}\sum_{p\ne0}[K_p]_n=\frac{11}{24\pi^2}.
$$
Scale $p=y/n$. Since $E\ge c|p|$ on the centered zone and
$B_p$ is bounded, exponential domination applies. The radial
integral is $\int_0^\infty r^2 e^{-2r}dr=1/4$. The same log
that accumulates in the static slope is encoded by a positive
inverse-cube tail of the quadratic action. At fixed $L$ this
tail eventually has exponential cutoff.

## 4. Independent checks

[check_response.py](check_response.py) compares the six
plaquette forms with a real-space second difference on a
$6\times3^3$ Wilson lattice. It also builds the vector and ghost
matrices before simplification and differentiates log determinants
on a finite circle. [check_memory.py](check_memory.py) uses
separated impulses and compares against (2).

| $L$ | Full at $s=0$ | Two scalars at $s=0$ | Full at $\nu=\pi/2$ |
|---:|---:|---:|---:|
| 8 | −0.177907 | 0.004483 | −0.153566 |
| 32 | −0.243312 | 0.010261 | −0.163566 |
| 128 | −0.307753 | 0.016109 | −0.164270 |

These are contributions per site to the kinetic coefficient.
The reported slopes from the last doubling are −0.04646 and
+0.00422, compared with −0.04644 and +0.00422 analytically.
