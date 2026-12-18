# E38. Removing the seven-eighths loss with four conditional redraws

[E32 setup](E32-average.md) · [E33 identity](E33-midpoint.md) · [E37 Gaussian calculation](E37-seven-eighths.md) · [Checks](check_four_redraws.py)

**Result.** The averaged test can use the same stationary triples
and remove the leading error on the entire Gaussian singlet cube,
including the unknown relative color frame. The new lower estimate
divided by the actual gap tends to **one** at fixed stride as the
side grows. Both gaps go to zero. The [fixed diffusion theorem](E39-diffusion.md)
extends the cancellation to nonlinear systems in a different limit.
The [three-state obstruction](E40-bottleneck.md) shows why neither
limit gives a uniform result along an interacting trajectory.

## 1. An all-functions test

Use E32's $A,X,Y$, $M=M_A$, $g=f(Y)-P^2f(A)$, and
$N_j=E\langle g,M^jg\rangle_{\nu_A}$, with $D=N_0$.
For a scalar polynomial $p$ set
$$
 Q_p=E\langle g,p(M)g\rangle_{\nu_A},\qquad
 T_p=\sup_{D>0} Q_p/D .
$$
For $p(u)\ge u$ on $[0,1]$, E32 gives
$$
 T_p\ge c_1,\qquad
 m\ge (2s)^{-1}\log((1-T_p)/T_p)\quad\text{if } T_p<1/2 .
$$
For nondecreasing $p$, $T_p$ on a finite product of independent
chains equals the maximum of the component values. In E32 §2 use
the joint spectral calculus on each orthogonal component, where
$p(\prod_i u_i)\le p(u_j)$ for the active coordinate $j$.
The resulting one-coordinate bound still applies to a function
independent of its own starting point before centering.

We exclude a linear term since $N_1/D$ already restates the spectral
question. The old margin used $p_2=u+(u-1/2)^2=1/4+u^2$.
To absorb the next contribution define $F=(1-2u)(1-4u)$ and use
$$
 \begin{aligned}
 p_4(u)&=u+F^2/12
 =1/12+(13/3)u^2-8u^3+(16/3)u^4,\\
 p_5(u)&=u+(1-u)F^2/13 .
 \end{aligned}
$$
Both have zero linear coefficient. In particular
$$
 Q_{p_4}=D/12+\tfrac43 N_2+
          \tfrac{16}3 E\|M^2g-\tfrac34Mg\|^2 .
$$
**Combine the moments on the same function before taking the supremum.**
The negative cubic coefficient makes separate upper bounds insufficient.
Four and five refer to maximum powers of the redraw operator.

Both polynomials are nondecreasing. For the fourth,
$3p_4'=2u(32u^2-36u+13)$. For the fifth write
$H_j=(1+\cos(j\arccos(1-2u)))/2$. Then $0\le H_j\le1$,
$|H_j'|\le j^2$ by the sine multiple-angle inequality and
$H_2H_3=(1-2u)^2(1-u)(1-4u)^2$.
In particular $p_5-u\le(4/13)(p_2-u)$ **on the full interval**.
Thus a fifth redraw preserves every strict threshold pass of E32.
This comparison concerns passing the threshold. The old mass
estimate used $\sqrt{c_2}$ and can be numerically better far from it.

Put $L=D/2-N_1=\|(I-P^2)f\|^2/2$ and $B_j=Q_{p_j}-N_1$.
The new margin is exactly
$$
             D/2-Q_{p_4}=L-\tfrac1{12} E\|F(M)g\|^2 .
$$
E33 identifies the first factor of $F$ with the centered midpoint
error up to a constant. The second factor removes the innovation
of degree two in a short Gaussian step.

## 2. First keep the color frames

In E37 notation $x=r_{\max}^2=e^{-sm}$, where $m$ here denotes
the singlet mass, $t=x/(1+x)$ and $w=2x^2/(1+x^2)$.
For the full Gaussian transition with the test functions restricted
to singlets, every nondecreasing $p$ gives exactly
$$
                  T_p^{\rm full}=w p(t)+(1-w)p(t^2).
$$
Indeed, in the Hermite decomposition of E37 §1 the argument of $p$
is the product of the selected $t_i$ conditioned on a nonempty
selection. The probability of one selection is at most $w$. Two or
more give an argument at most $t^2$. The centered square of a slow
vector attains both bounds. Taking $p(u)=u$ gives $c_1=x^2/(1+x^2)$.
Since $t=1/2+O(1-x)$ and $t^2=1/4+O(1-x)$, both new polynomials
cost $O((1-x)^2)$ above $c_1$ without tuning.

## 3. Then discard the frames

A polynomial of a compression generally differs from the compression
of the polynomial. We handle this explicitly. Fix the E23 free cube
with $n$ **vertices** per side and fixed stride. Write
$\delta=1/2-c_1\asymp_s n^{-1}$.
At fixed full $A=a$, let $\Pi$ be conditional expectation onto the
orbit of $Y$. The orbit operator on this subspace is $M'=\Pi M\Pi$.
Indeed $P$ sends invariant functions to invariant functions, and the
law of $([X],[Y])$ given $a$ depends only on $[a]$. Thus after
conditioning on $[Y]$ one has the orbit redraw. Centering is the
same on both spaces. We use primes for the orbit errors below.

On centered fibers $0\le M'\le t I\le I/2$ by compression.
Thus $B'_4\le B'_2/3$ and $B'_5\le B'_4$.
The upper bound $U$ in E37 gives
$$
 B'_2=N'_2+D/4-N_1\le L-(1/4-U)D,\qquad
 1/4-U=(7/8)\delta+O(\delta^2).
$$
Split any centered singlet $f=f_0+f_1$ into the lowest excited
eigenspace and its orthogonal complement off constants. Both $D$
and $L$ split. The former space consists of the six centered scalar
products of the three slow color vectors. On it $L=\delta D$ and
$$
                     B'_4(f_0)=O_s(\delta^2)D(f_0).             \tag{1}
$$
To prove (1), expand
$$
 F(M')g=\Pi F(M)g-8\Pi M(I-\Pi)Mg .
$$
The first term has the required squared bound by §2. The squared
projection loss $E\|(I-\Pi)Mg\|^2$ is $O_s(n^{-3})$ for a normalized
centered square by the independent reference vectors in E37 §2.
The same holds for squares of normalized sums and differences of
slow vectors by orthogonal invariance of their joint law. Polarization
and the fixed six-dimensional basis give the bound times $\|f_0\|^2$.
Since $D(f_0)=(1-x^4)\|f_0\|^2$, this proves (1).

On the complementary space $L(f_1)\ge1.10\,\delta D(f_1)$ for
all sufficiently large $n$. Indeed on energy $E$ the ratio $L/D$
is $\tfrac12\tanh(sE)$. By E23 the smallest one-vector Laplacian
eigenvalue is $2\ell_1$ and the next is $3\ell_1$ for large $n$.
A degree-two excitation outside the lowest space therefore has
energy ratio at least $(1+\sqrt{3/2})/2+o(1)$ relative to the
lowest singlet. Higher degrees cost at least $3/2$ times as much.

For either new error use positivity to bound the mixed term by
$B'_j(f)\le11 B'_j(f_0)+1.1 B'_j(f_1)$. On the second space the
remaining coefficient in units of $\delta D(f_1)$ is at least
$$
 (1-1.1/3)1.10+(1.1/3)(7/8)+O(\delta)>1 .
$$
On the first it is at least $1-O_s(\delta)$. Consequently
$c_1\le T_{p_j}^{\rm orbit}\le c_1+O_s(\delta^2)$ for $j=4,5$.
The mass estimate is $m-O_s(n^{-2})$. This proves the stated
limit for **all** endpoint functions on the orbit space.

## 4. Ordered Wilson limit

For the fixed free spatial SU(2) cube send $\beta$ to infinity
first as in E37 §3. Here are the extra continuity details for
higher powers. Work in square-root density coordinates. The map
from the input $f$ to $Mg$ on $(A,Y)$ is compact and converges in
operator norm. In E37 notation it is $C_n T_n$ minus the inclusion
of $T_n^2$ as a function of $A$. The inclusions converge strongly
by convergence of square-root joint densities, and $T_n^2$ converges
in norm to a compact operator.

On the pair space $M$ itself converges strongly. The two conditional
expectations between $(A,X)$ and $(A,Y)$ converge strongly in both
directions by the same square-root triple density argument in E37 §3,
now testing bounded functions of a pair. Their composition is $M$.
For $k\ge2$ write $N_k=\langle Mg,M^{k-2}Mg\rangle$ on the joint
space. Strong convergence of the middle contraction sandwiched by
norm-convergent compact maps gives norm convergence of each form.
Take out the constant coefficient of $p_j$ before applying E37's
coercive denominator argument. The remaining polynomial is
nonnegative and vanishes at zero, so extra directions outside the
chart or orthogonal to invariant functions cannot increase its
supremum. Add the constant back afterwards. This extends the ratio
limit to the same ordered limits as E37. No error estimate here
is uniform as the spatial graph and coupling grow together.
