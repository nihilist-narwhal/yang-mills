# E37. A sharp seven-eighths bound for the averaged midpoint test

[E23 cube](E23-cube.md) · [E32 criterion](E32-average.md) · [E33 midpoint](E33-midpoint.md) · [Checks](check_singlet.py)

**Question.** E36 rules out a pointwise curvature proof on the
periodic Wilson slice at weak coupling. Can the averaged criterion
retain a substantial fraction of a vanishing gap despite unknown
relative color frames and a growing number of modes?

**Result.** In the Gaussian singlet transfer of E23, at every
positive integer stride and every finite spatial side, let
$$
 m_{\rm test}=\frac1{2s}\log\frac{1-\sqrt{c_2}}{\sqrt{c_2}},
$$
where $c_2$ tests **every** square-integrable endpoint function.
Then
$$
              \frac78\,m_{\rm true}\le m_{\rm test}\le m_{\rm true}.
                                                               \tag{1}
$$
At any fixed stride the ratio tends to $7/8$ as the cube grows.
Both statements carry over to the free spatial SU(2) Wilson cube
in the ordered limits of E23, weak coupling first at fixed size.
The true gap in this control goes to zero. There is no assertion
for the interacting scaling trajectory or the periodic spatial torus.

## 1. A Gaussian calculation with two separate endpoint frames

Rescale the vacuum modes to unit variance. For each independent
color vector the unrestricted stationary transition is Gaussian
autoregression with correlation $r_i\in(0,1)$ at stride $s$.
Write $r=\max_i r_i$ and $x=r^2$. On the singlet space one retains
functions invariant under simultaneous color rotation within a slice.
The transition commutes with this action. Its largest centered
singlet eigenvalue is $x$: there is no linear invariant and the
centered square of a slow vector is invariant. Thus
$m_{\rm true}=-\log(x)/s$.

Use a path $A,X,Y$ of the unrestricted transition. The orbit path
has the physical law. For an invariant $f$, $P f$ and $P^2 f$
remain invariant. E32's second numerator is
$$
 N_2=E\big(E[P f(X)\mid [A],[Y]]-P^2 f(A)\big)^2 .
$$
Revealing the two complete color frames can only increase this
quantity by orthogonal projection. The denominator
$D=\|f\|^2-\|P^2 f\|^2$ stays the same. We bound the full-frame
numerator on functions without Hermite degrees zero and one.

Condition on $A$. For scalar component $i$, counting each color
component separately, the standardized innovations of $X_i,Y_i$
have correlation $r_i/\sqrt{1+r_i^2}$. Thus the fiber operator
$M_A$ of E32 has eigenvalues $t_i^j$ on innovation Hermites of
degree $j$, where $t_i=r_i^2/(1+r_i^2)$. A normalized Hermite
of the original $Y_i$ splits over
$$
             Y_i=r_i^2 A_i+\sqrt{1-r_i^4}\,\xi_i
$$
by the binomial formula for Hermites. Here $\xi_i$ is a standard
normal independent of $A$. For a multi-index, list its Hermite
factors with repetitions. Each factor contributes to the innovation
with probability $1-r_i^4$ independently in the **squared**
coefficients. Products in the $A$ and innovation bases are
orthogonal, also across distinct original multi-indices since their
two degrees sum componentwise to the original index.

Let $S$ be the selected set of innovation factors. The denominator
for a unit basis element is $\Pr(S\ne\varnothing)$, and the
full-frame quotient is
$$
 E\left[\prod_{j\in S}t_j^2\ \middle|\ S\ne\varnothing\right].
$$
Every multi-index under consideration has at least two factors.
With $t=x/(1+x)$ the product is at most $t^2$ for one success
and $t^4$ for two or more. Conditional on any success the chance
of exactly one is at most $2x^2/(1+x^2)$. Indeed the odds of each
success are at least $(1-x^2)/x^2$, and the second elementary
symmetric sum of the odds is at least $(1-x^2)/(2x^2)$ times
the first. Consequently
$$
 c_2\le U(x)=\frac{2x^2t^2+(1-x^2)t^4}{1+x^2}
            =\frac{x^4(3+x)}{(1+x)^3(1+x^2)}.                \tag{2}
$$
A centered square of a slow color vector attains equality in
the **full-frame** computation. For arbitrary $L^2$ functions
use finite Hermite expansions and continuity of the contractions.

We have $\sqrt{U(x)}\le x^{7/4}/(1+x^{7/4})$. After squaring,
writing $y=x^{1/4}$ and clearing positive factors the difference is
$$
 (1+y^4)^3(1+y^8)-y^2(3+y^4)(1+y^7)^2
 =(1-y)^2[2y^9(1-y^2)+4y^8+1-y^4+2y(1-y^2)] .
$$
This proves the lower bound in (1). The upper one is E32.

## 2. Why the constant is sharp despite gauge projection

Take the E23 cube with $m$ vertices along each side at fixed stride.
For a slow vector indexed 1 use $f(Y)=|Y_1|^2-3$.
Then $D=6(1-x^4)$. The full conditional expectation of $P f(X)$
depends on $A_1,Y_1$ via their two lengths and the cross term
$b\,A_1\cdot Y_1$ with $b=2x r^2/(1+r^2)^2$, by Gaussian regression.
Only that cross term uses the relative frame. Replace it using
$$
 B=\frac{\sum_{i\ne1}A_iY_i^*}{\sum_{i\ne1} r_i^2},\qquad
                  A_1^*B Y_1 .
$$
Here $i$ now runs over independent **vectors**, and star denotes
transpose. The replacement is observable from the two separate
orbits because the two endpoint rotations act on the left and
right of $B$. In the original common frame $E B=I$, and $B$ is
independent of the slow pair. Its mean squared Frobenius error is
$O_s(m^{-3})$: there are order $m^3$ independent summands of
bounded second moment and each $r_i$ is bounded below at fixed
stride since $\lambda_i\le12$. Thus the squared error in predicting
the full conditional expectation from the two orbits is at most
$O_s(m^{-3})$. The orthogonal projection loss in $N_2$ is exactly
the minimum such squared error.

By E23, $-\log r=s\operatorname{arcosh}(1+4\sin^2(\pi/(2m)))$
is of order $1/m$. Dividing by $D$ gives
$$
                   U(x)-O_s(m^{-2})\le c_2\le U(x).
$$
The logarithmic expression in (1) has bounded derivative near
$c_2=1/4$. The factorization following (2) gives
$m_{\rm test}=(7/8)m_{\rm true}+O_s(m^{-2})$. This is a concrete
way many individually faster modes can restore the missing frame.

For a numerical check write $c_i=r_i^2$ and sum over reference
vectors other than the slow vector chosen above. Wick contraction
gives the following explicit upper bound on the numerator loss:
$$
 b^2\frac{\sum_{i\ne1}[9+6x^2+(3+12x^2)c_i^2]}
                 {(\sum_{i\ne1}c_i)^2}.
$$
Indeed for $C=A_iY_i^*-c_i I$, the covariance of its entries
$C_{jk},C_{lm}$ is
$\delta_{jl}\delta_{km}+c_i^2\delta_{jm}\delta_{kl}$.
Conditioning on $C$ gives
$E[(A_1^*C Y_1)^2\mid C]=\|C\|_{\rm HS}^2+
x^2[(\operatorname{tr} C)^2+\operatorname{tr}(C^2)]$.
Combine this estimate with (2) and $c_2\ge c_1^2$ from E32.
At stride one [the script](check_singlet.py) gives the following
floating-point evaluations of the two bounds on the mass ratio.

| Vertices per side | Lower | Upper |
|---:|---:|---:|
| 32 | .87723 | .97217 |
| 64 | .87610 | .92078 |
| 128 | .87555 | .89753 |
| 256 | .87527 | .88621 |

## 3. Passing the supremum through the fixed-graph limit

An $L^2$ convergence claim about a **single** reading would not
justify convergence of $c_2$. Here is a stability argument.

After the E23 density and coordinate changes use a common Lebesgue
space, extending kernels by zero outside their charts. Project
onto singlets by averaging the output rotation. This gives a
nonnegative, separately invariant symmetric kernel. Including all
raw endpoint functions in the supremum has the same effect as
restricting to singlets: group averaging $f$ preserves the numerator
and reduces the denominator. Write $T_n$ for these stride kernels
normalized to top one. They converge in Hilbert–Schmidt norm to
$T$ at fixed size by E23, hence in operator norm, and the positive
unit ground vectors $u_n$ converge in $L^2$ by simplicity. The
limit ground vector is positive almost everywhere.

The stationary triple density
$p_n(a,z,y)=u_n(a)T_n(a,z)T_n(z,y)u_n(y)$ converges in $L^1$.
Expand differences one factor at a time and use the Hilbert–Schmidt
bounds on absolute kernels and $L^2$ bounds on the outer factors.
Hence $\sqrt{p_n}\to\sqrt p$ in $L^2$. In square-root coordinates
define the contraction $C_n$ taking a midpoint function to its
conditional expectation given the endpoints. More explicitly it
takes $u_n g$ to $\sqrt{p_n^{AY}}\,E_n[g(X)\mid A,Y]$, with zeros
off support. It converges strongly to $C$. To see this for bounded
$g$, at each endpoint pair put $v=\sqrt{p_n(a,\cdot,y)}$.
The expression $\langle v,gv\rangle/\|v\|$ extended by zero is
$3\|g\|_\infty$-Lipschitz in $v$ by subtracting numerators at
the larger norm and comparing denominators. Integrate the square,
then use $u_n g\to ug$, density of bounded multiples of $u$, and
contractivity.

Since $T$ is compact, $C_nT_n\to CT$ in **operator norm** by
finite-rank approximation. In coordinates $v=u_n f$ the numerator
is $\|C_nT_n v\|^2-\|T_n^2 v\|^2$ and the denominator is
$\|v\|^2-\|T_n^2 v\|^2$. Both forms converge in norm. Add the
ground projection to the denominator to make it uniformly coercive,
which leaves the quotient supremum unchanged as the numerator
annihilates the ground state. Extension by zero outside the chart
adds no positive quotient. This proves the claimed convergence
of $c_2$, with no uniform-in-size perturbation assertion.
