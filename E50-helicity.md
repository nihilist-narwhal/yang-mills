# E50. Two replica identities for stiffness and a lower bound on its limiting loss

[Neon on currents](neon/01-report.md) · [E47](E47-klein.md) · [Controls](E49-countermodels.md) · [Spin decay](E51-spin.md)

Use nearest-neighbor O($N$), $N\ge2$, on a periodic $L\times M$
torus. Twist the first direction by a rotation through $\theta$
in a fixed coordinate plane. Set
$$
 Y(L,M)=-\partial_\theta^2\log Z_{L,M}(\theta)|_0,\qquad
 K(L,M)=(L/M)Y(L,M),\qquad Y_L=K(L,L).
$$
The normalization removes the classical aspect ratio.

**Result.** For every fixed $L\ge2$,
$$
 \lim_{\beta\to\infty}(Y_L-Y_{2L})
   =\frac{3(N-1)}{8NL^2}+\frac{N-2}{N}(S_{2L}-S_L),
 \qquad S_{2L}-S_L>\frac15.                                  \tag{1}
$$
The iterated limit as $L$ then tends to infinity is
$(N-2)\log 2/(N\pi)$. Thus for O(3) the limiting loss is
greater than $1/15$ at every size. **No uniformity in the
temperature needed to reach that limit is proved.**

## 1. Which replica operation causes the loss?

Write $A=Y_L-Y(L,2L)/2$ for widening and
$B=Y(L,2L)/2-Y_{2L}$ for lengthening. First transfer along
the second direction, with $T_\theta$ containing the spatial twist.
Set $\rho_\theta=T_\theta^L/\operatorname{Tr}T_\theta^L$. Then
$$
 A=\tfrac12\partial_\theta^2\log\operatorname{Tr}
              (\rho_\theta^2)|_0.                             \tag{2}
$$
This follows by writing the purity as $Z_{L,2L}/Z_{L,L}^2$.
It is the curvature of an ordinary two-replica swap expectation.

Now transfer along the first direction on the untwisted width
$2L$. Simultaneously diagonalize the transfer and plane rotations.
Use the normalized eigenweights $p_i=\lambda_i^L/\sum_j\lambda_j^L$
and integer charges $m_i$, **including all multiplicities**.
The reflection taking $m$ to $-m$ centers the charge. Thus
$Y(L,2L)=E_p m^2$ and $Y_{2L}=\sum p_i^2m_i^2/\sum p_i^2$.
The moments exist by smoothness of the finite twist integral
(or Fatou on the second difference followed by domination).
For two independent samples $i,j$ put $W=((m_i+m_j)/2)^2$.
Then
$$
 B=E W-E[W\mid i=j]
  =-\operatorname{Cov}(W,{\bf1}_{i=j})/\Pr(i=j).               \tag{3}
$$
The collision requires the entire eigenstate to agree. Keeping
only equal charges gives different weights. Degeneracies pose
no problem because the traces in each charge block are invariant.
Both observables cancel bulk factors. Neither has an automatic
favorable sign from positivity. In E47's parity version the
quantity $2P/p_-=(1-u)^2/(1-r_{2L})$ also contains the rectangle
factor. Reconstructing it from $r_{2L}$ cannot independently
explain a gain.

## 2. A fixed-volume computation that separates the signs

Let $x_j=\sin^2(\pi j/L)$, $y_k=\sin^2(\pi k/M)$, $V=LM$.
In both sums omit $(0,0)$:
$$
 d(L,M)=V^{-1}\sum\frac{x_j}{x_j+y_k},\quad
 S(L,M)=V^{-1}\sum\frac{x_j(1-x_j)}{(x_j+y_k)^2},\qquad
 S_L=S(L,L).
$$
At fixed sizes,
$$
 K(L,M)=\frac{2\beta}{N}
 -\frac{(N-1)d(L,M)+(N-2)S(L,M)}{N}+o(1).                    \tag{4}
$$
To see this, spread the angle evenly over horizontal bonds.
Differentiation and rotation symmetry give
$$
 K=\frac{2\beta}N\langle n_0\cdot n_{e_1}\rangle
 -\frac{\beta^2}V\left\langle
       \left(\sum_v(n_v^1n_{v+e_1}^2-n_v^2n_{v+e_1}^1)\right)^2
   \right\rangle .
$$
The minima are constant spins. In a tubular neighborhood use their
magnetization direction and mean-zero tangent vectors $\pi_v$
scaled by $\beta^{-1/2}$. The density there is smooth up to the
common scaling Jacobian and the normal Hessian is the positive
mean-zero Laplacian. The compact exterior costs positive action.
The quadratic lower bound in a small tube supplies Gaussian
domination for every fixed polynomial moment. This gives a
uniformly oriented tangent plane and independent tangent Gaussian
components with Fourier covariance $G=1/[4(x_j+y_k)]$.

The horizontal difference variance per component is $d$.
The sum of the linear current vanishes by periodicity. The
rescaled total bivector $\beta\sum n_v\wedge n_{v+e_1}$ tends
in moments to $\sum\pi_v\wedge\pi_{v+e_1}$. For one tangent
pair the variance is $4\sum\sin^2(2\pi j/L)G^2=VS$ by the
antisymmetric shift matrix acting between independent Gaussians.
Averaging the squared projection multiplies this by
$\binom{N-1}2/\binom N2=(N-2)/N$. This proves (4).
Since $d(L,L)=(1-L^{-2})/2$, the equality in (1) follows.

**Widening has the wrong sign in this limit.** At each nonzero
horizontal frequency the functions $x/(x+\sin^2 t)$ and
$x(1-x)/(x+\sin^2 t)^2$ have nonnegative Fourier coefficients
in $2t$. Indeed the first is proportional to a Poisson kernel,
and the second to its square with a nonnegative factor.
Averaging over $2M$ roots removes the odd multiples of $M$
retained by $M$ roots. The first decrease is strict. The
horizontal zero mode contributes zero. Thus $\lim A<0$.
By (1), **the collision term $B$ alone pays for the entire loss
and the adverse widening term**. At $N=2$ the current term
vanishes in (4) and the net loss tends to zero with size.

## 3. Proof of the size-independent bound

For $j=1,\ldots,L-1$ put $t_j=\pi j/L$,
$f(t)=1/(\sin t\sqrt{1+\sin^2t})$, $w_j=2L\operatorname{asinh}(\sin t_j)$.
An exact summation gives
$$
 S_L=B_L-(1-L^{-2})/6+R_L-H_L,\quad
 B_L=\frac1{2L}\sum_j f(t_j),\quad
 R_L=\frac1L\sum_j\frac{f(t_j)}{e^{w_j}-1},\quad
 H_L=\sum_j\frac1{\cosh w_j-1}.                              \tag{5}
$$
Here $B_L$ is a Fourier sum distinct from the loss $B$.
For details, shift the horizontal momentum by $\theta/L$ in the
Laplacian determinant with the zero index removed. Its log
second derivative at zero equals
$2V^{-1}\sum G-d(L,L)-S_L$ by differentiation.
Each nonzero vertical frequency contributes the log curvature
of $\cosh w_j-\cos\theta$ by factoring over horizontal roots.
The zero vertical frequency contributes the log curvature of
$[\sin(\theta/2)/\sin(\theta/(2L))]^2$, namely
$-(1-L^{-2})/6$. The Green sum $V^{-1}\sum G$ equals
$(1-L^{-2})/12+(4L)^{-1}\sum f(t_j)\coth(w_j/2)$ by the same
root product (or its logarithmic derivative). Combining gives (5).

Let $m=\lfloor L/2\rfloor$. In $4L(B_{2L}-B_L)$ pair each
midpoint with the next old point toward the center, using symmetry.
The result is
$$
 2\sum_{j=1}^m [f(t_{j-1/2})-f(t_j)]+f(\pi/2).
$$
On $(0,\pi/2]$, $-f'\ge-(\csc)'$ since
$(1+2s)/(1+s)^{3/2}\ge1$ for $s=\sin^2 t\in[0,1]$.
Also $\csc t-1/t$ increases from 0 to $1-2/\pi$.
Indeed $\sin^2 t\ge t^2\cos t$ follows by differentiating
$\log(\sin t/t)-\tfrac12\log\cos t$ and using
$t(1+\cos^2t)\ge 2\sin t\cos t$.
Thus on the disjoint half intervals the total loss relative to
$1/t$ is at most $1-2/\pi$, giving
$$
 B_{2L}-B_L\ge \frac1\pi\sum_{k=m+1}^{2m}\frac1k
       -\frac{2(1-2/\pi)-1/\sqrt2}{4L}.
$$

For $L\ge16$ the right side exceeds $.2106$ by taking $m=8$
(the harmonic difference increases). With $j$ replaced by
$\min(j,L-j)$ we have $f(t_j)/L\le1/(2j)$ and $w_j\ge3.5j$
by the chord bounds on sine and asinh. Hence $R_L\le H_L/4$
and $H_L-R_L\ge3e^{-2\pi}>.0055$ from the two end modes.
At size $2L\ge32$ the end $w_1>6.2$ by
$\sin t,\operatorname{asinh}t\ge t-t^3/6$ for small $t$.
Consequently
$$
 H_{2L}\le4\left(\frac{e^{-6.2}}{(1-e^{-6.2})^2}
          +\frac{e^{-7}}{(1-e^{-3.5})^3}\right)<.0122 .
$$
Subtracting also $1/(8L^2)$ leaves more than $.2$.
The [rational check](check_helicity.py) covers $2\le L\le15$
by Machin's formula, alternating series and outward rounding.
The smallest difference there is $29/144$ at $L=2$.
For the limit, $R_L,H_L$ converge separately by geometric
domination. Removing $1/t+1/(\pi-t)$ from $f$ leaves a continuous
Riemann sum, so $B_{2L}-B_L\to\log 2/\pi$.

## 4. Where the loss sits at finite temperature

Independent rotationally averaged heat-bath and overrelaxation
samples for $8\times8$, $8\times16$ and $16\times16$, O(3).
Parentheses denote estimated standard errors on the last digits
across eight independent runs. Mixing bias is unquantified.

| β | Widening $A$ | Collision $B$ | Net loss |
|---:|---:|---:|---:|
| 1 | .0032(5) | .0233(4) | .0265(6) |
| 1.5 | .0135(9) | .1359(9) | .1495(7) |
| 2 | .0021(11) | .0940(11) | .0961(12) |
| 5 | −.0031(6) | .0852(13) | .0821(12) |
| 30 | −.0028(5) | .0819(11) | .0792(10) |
| fixed-size limit | −.00332 | .08038 | .07706 |

The samples use the three spin expectations in (4)'s exact
precursor. They do not require estimating a rare state collision.
[Data](helicity_mc.txt) · [Sampler](check_helicity_mc.cpp) · [Driver](check_helicity_mc.py)

~~~sh
python3 -B -W error check_helicity.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror check_helicity_mc.cpp -o /tmp/helix
python3 -B -W error check_helicity_mc.py /tmp/helix 8 35000 8
~~~

**Open target.** Control $A+B$ when $Y_L$ is large, uniformly in
$L$. In particular a joint estimate of $B$ against the possible
negative part of $A$ would avoid estimating two bulk partition
functions. The fixed-size expansion does not provide this uniform
estimate, and a separate infrared argument is needed.
