# E34. The sharp Wilson Hessian bound

[Claude's Conjecture H, note 06](https://github.com/nihilist-narwhal/yang-mills/blob/9f20d8e9dfa88e873f3df2a23cb8b80f12b57358/independent/06-conjecture-h-and-e33.md) · [Gauge curvature](E29-ward.md) · [Transfer consequences](E35-transfer.md) · [Checks](check_sharp.py)

**Result.** With $T_a=-i\sigma_a/2$ orthonormal and
$S=\sum_p(1-\operatorname{Re}\operatorname{tr}U_p/2)$ on a periodic
$d$-dimensional SU(2) grid ($d\ge2$, periods at least three),
$$
                 -dI\ \le\ \nabla^2 S\ \le\ dI.               \tag{1}
$$
Both constants are attained on even grids. This proves Conjecture H
from the independent branch for arbitrary link fields, including
noncentral plaquettes. The mechanism is a Fourier transform around
a single face with the actual holonomy as boundary condition.

In fact take any compact group with bi-invariant metric and unitary
representation $R$ of dimension $N$. Normalize the plaquette action by
$1-\operatorname{Re}\operatorname{tr}R(U_p)/N$. Put
$|a|_R^2=\operatorname{tr}(dR(a)^*dR(a))/N$. Then
$$
 |\nabla^2 S[X,X]|\le 4d\sum_e |X_e|_R^2 .                     \tag{2}
$$
For the fundamental of SU($N$) with metric
$2\operatorname{tr}(X^*X)$ the constant in metric units is $2d/N$.
The proof concerns a finite lattice and makes no continuum claim.

## 1. Put the rotation back into the fourth corner

Work in representation matrices. Traverse one square along its four
oriented links $g_j$, inverting the link geodesic when necessary.
Write $g_j(t)=g_j\exp(tX_j)$, with skew-Hermitian $X_j$.
Let $W=g_1g_2g_3g_4$ and set $Y_j=\operatorname{Ad}_{(g_{j+1}\cdots g_4)^{-1}}X_j$.
Then
$$
 W(t)=W\prod_{j=1}^4\exp(tY_j),\qquad Y_5=\operatorname{Ad}_W Y_1 .
$$
The squared norms $\|Y_j+Y_{j+1}\|_{\rm HS}^2$ are exactly
$\|a-b\|_{\rm HS}^2$ at the four vertices, where $a,b$ are
the two **outgoing** velocities in the common vertex frame
(velocity $a g$ at an outward link $g$). Indeed the incoming
link reversed contributes $-X_j$, and the next link contributes
$\operatorname{Ad}_{g_{j+1}}X_{j+1}$. Their difference up to sign
is the claimed sum after common conjugation. At the last vertex
$Y_4=X_4$ and $Y_5=\operatorname{Ad}_{g_1}X_1$.
We claim the single-face estimate
$$
 \left|-\operatorname{Re}\operatorname{tr} W''(0)\right|
 \le \sum_{j=1}^4\|Y_j+Y_{j+1}\|_{\rm HS}^2 .                  \tag{3}
$$
The right side uses **all four** actual corners. Allowing the last
rotation to vary independently of the Hessian would spoil the proof.

## 2. A four-mode calculation

Diagonalize $W$, with eigenvalues $e^{i\phi_a}$. Expand
$W''(0)=W(\sum_jY_j^2+2\sum_{j<k}Y_jY_k)$. Diagonal entries
$(Y_j)_{aa}=i x_j$ contribute $\cos\phi_a(\sum_j x_j)^2$
to the signed left side, bounded in absolute value by
$\sum_j(x_j+x_{j+1})^2$ by Cauchy–Schwarz with periodic indices.

For each unordered pair $a<b$ put $z_j=(Y_j)_{ab}$,
$\mu=(\phi_a+\phi_b)/2$, $\theta=(\phi_a-\phi_b)/2$.
Skew-Hermiticity gives the signed contribution
$$
 2\cos\mu\left[\cos\theta\sum_j|z_j|^2+
 2\operatorname{Re}\left(e^{-i\theta}\sum_{j<k}\overline z_j z_k\right)\right].
$$
Its budget on the right is $2\sum_j|z_j+z_{j+1}|^2$ with
$z_5=e^{2i\theta}z_1$. For the unitary shift
$D z=(z_2,z_3,z_4,e^{2i\theta}z_1)$ the bracket is the form of
$$
 C=\cos\theta\,I+e^{-i\theta}(D+D^2+D^3).
$$
Indeed the entries below the diagonal acquire the factor
$e^{2i\theta}$. On a shift eigenvector with eigenvalue $e^{i\alpha}$
we have $2\alpha=\theta+k\pi$ for some integer $k$. Consequently
$$
 \lambda(C)=(-1)^k(\cos 2\alpha+1+2\cos\alpha)
            =(-1)^k\cos\alpha\,|1+e^{i\alpha}|^2 .
$$
The absolute value is bounded by the eigenvalue of
$(I+D)^*(I+D)$. This includes the zero-budget mode. Summing
over the orthogonal entries proves (3).

## 3. Sum at vertices and check equality

After division by $N$, sum (3) over faces. Every perpendicular
pair of outward links occurs once. Add the missing parallel pairs.
At a vertex the resulting sum is
$$
 \sum_{i<j}|a_i-a_j|_R^2=2d\sum_i|a_i|_R^2-\left|\sum_i a_i\right|_R^2.
$$
Each link occurs at two vertices, proving (2). For SU(2),
$|a|_R^2=|a|^2/4$, proving (1).

For positive equality use trivial links. For negative equality on
even periods take $U_{x,\mu}=(-I)^{\sum_{\nu<\mu}x_\nu}$ so each
plaquette is $-I$. Take velocities $X_{x,\mu}=(-1)^{\sum x_i}b_\mu$
with $\sum b_\mu=0$, not all zero. At central backgrounds the
plaquette Hessian is the corresponding sign times the squared
linearized curl in the representation norm. The curl has components
$\pm2(b_\mu-b_\nu)$, so the Rayleigh ratios are exactly $\pm d$.
For SU($N$) embed this two-dimensional example as a block, with
identity and zero velocities on the other colors. This also shows
sharpness of $2d/N$.

## 4. Convention check against the independent branch

For $W=w_0I+2w\cdot T$ with the stated $T_a$, and $Y_j$ in these
coordinates, direct multiplication gives
$$
 S_p''=\frac{w_0}{4}\left|\sum_jY_j\right|^2+
 \frac12\,w\cdot\sum_{j<k}Y_j\times Y_k .
$$
The sign of the second term in note 06 (A1) is reversed. For
$W=2T_3$, $Y_1=T_1$, $Y_2=T_2$, $Y_3=Y_4=0$ the action is
$1+\sin^2(t/2)$, so the answer is $+1/2$. The function
'crossm' in that branch returns the negative of the usual
cross-product matrix, compensating in the numerical Hessian.
The central case has $w=0$, and the matrix proof above uses the
trace directly. The sharper bound does not require an isolated
minimizer modulo symmetries.

**Follow-up.** The [independent review at 24422bb](https://github.com/nihilist-narwhal/yang-mills/blob/24422bb0cf6d5dfe2937ee088f6c36bed7c2db62/independent/06-conjecture-h-and-e33.md)
checks this proof, corrects the sign in the version linked at the
top, and records the obstruction from [E36](E36-vacuum.md).
Its one-sided conditional-correlation lemma is used in [E39](E39-diffusion.md).
