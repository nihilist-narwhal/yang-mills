# E40. A bottleneck defeats every fixed degree of redraws

[E32](E32-average.md) · [E38 polynomial test](E38-redraw.md) · [E39 fixed systems](E39-diffusion.md) · [Checks](check_four_redraws.py)

**Scope.** Consider any nondecreasing polynomial $p$ on $[0,1]$
with $p(u)\ge u$ and $p'(0)=0$. The last condition excludes the
one-redraw term which would allow a direct restatement of the gap.
The coefficients may depend on the chain. On a family of strictly
positive reversible three-state chains with positive spectrum and
gap $m\downarrow0$, passing $T_p<1/2$ at stride one requires
$$
                       \deg p=\Omega(m^{-1/4}).
$$
Even without monotonicity, every fixed degree fails on a suitable
finite independent product. These are obstructions to this class
of sufficient tests, with no claim that the Wilson vacuum has
this structure.

## 1. A vanishingly rare middle state

Fix $0<q<1/2$ and send $e\downarrow0$. Set
$$
 P_0=\begin{pmatrix}1-e&e&0\\ q&1-2q&q\\0&e&1-e\end{pmatrix},
 \quad \pi=\frac{(q,e,q)}{2q+e},\qquad
 P=(1-e^2)P_0+e^2\mathbf1\pi .
$$
Detailed balance is immediate. The centered eigenvalues are
$(1-e^2)(1-e)$ and $(1-e^2)(1-e-2q)$, both positive for small
$e$. Thus $m=e+O(e^2)$. The odd reading $f=(-1,0,1)$ attains
$c_1=1/2-e/2+O(e^2)$ and $D=4e+O(e^2)$.

Mix the spectral measures of the fiber redraw $M_a$ on the
centered reading using the squared lengths divided by $D$ as
in E32. The limiting probability law is
$$
 \begin{array}{c|ccc}
 u & 0 & z=(1-2q+2q^2)/(2-2q) & v=1/(2-2q)\\ \hline
 \text{weight} & q^3/(1-2q+2q^2) & 1/(4z) & (1-q)/2
 \end{array}
$$
In particular a nonzero fraction of the variance lies arbitrarily
close to **zero** even as the reading becomes arbitrarily slow.

To check this, at the left start write $\mu=P(a,\cdot)$,
$\nu=P^2(a,\cdot)$. In square-root coordinates
$R_{ij}=\sqrt{\mu_i}P_{ij}/\sqrt{\nu_j}$ and $M=R^*R$.
Here $\nu_{\rm mid}=(2-2q)e+O(e^2)$ and
$\nu_{\rm right}=qe+O(e^2)$. In the limit the left entry of $R$
is 1 and the remaining two-by-two block has rows
$$
 d=((1-2q)/\sqrt{2-2q},\sqrt q),\qquad (0,0).
$$
All off-block entries tend to zero. The centered reading multiplied
by $\sqrt{\nu/e}$ tends to $(0,\sqrt{2-2q},2\sqrt q)$.
Its last two entries have inner product one with $d$.
Thus the squared length along the eigenvalue $z=|d|^2$ tends to
$1/z$ in these units, leaving $2+2q-1/z$ at zero. The smaller
centered eigenvalue is $O(e)$ since
$\det M=(\det P)^2\prod_i\mu_i/\prod_i\nu_i=O(e)$.
The right start gives the same contributions. At the middle start
the odd reading spans its symmetry type, with
$\operatorname{Var}_\nu f\to4q(1-q)$ and
$\operatorname{Var}_\mu Pf\to2q$. This gives $v$ and the last
weight after multiplying by $\pi_{\rm mid}/D$.

## 2. Cost of dropping the linear term

Let $b(u)=p(u)-u\ge0$. Passing the threshold implies that
$E b(u)<1/2-c_1=O(e)$ under the preceding finite-$e$ spectral
law. At the small eigenvalue $u_e=O(e)$ the weight stays positive,
so $0\le p(0)\le p(u_e)=O(e)$ by monotonicity. At the middle-start
eigenvalue tending to $v>1/2$ the weight also stays positive.
It follows that $\sup_{[0,1/2]}|p|$ is bounded independently of $e$.
Markov's polynomial derivative inequality applied twice on this
interval gives $\|p''\|_\infty\le C n^4$ for degree $n\ge1$.
As $p'(0)=0$,
$$
             u\le p(u)\le p(0)+C n^4 u^2/2 .
$$
Take $u=1/(Cn^4)$, enlarging $C$ if needed. This gives
$p(0)\ge1/(2Cn^4)$ and proves the stated cost. A constant majorant
cannot pass either. The exponent is a lower bound only.

**Without monotonicity.** For any prescribed degree cap $n$, use
$n+1$ independent chains with distinct fixed $q$'s. Testing a
function of one coordinate reproduces its single-chain quotient
because the other redraws preserve constants. Hence each of the
$n+1$ separated middle-start eigenvalues would have $p(u)=u+O(e)$.
Interpolation at these nodes, whose limits are distinct, forces
$p'(0)\to1$ for $n\ge1$, a contradiction. This proof uses only the
pointwise majorant and absence of the linear term.

## 3. Numerical comparison

The script takes the supremum by generalized eigenvalues over
every endpoint reading, dropping one coordinate modulo constants.
The estimates below use the original square-root E32 bound and
the two new polynomials. Zero denotes failure of the strict test.
These finite-state computations use floating point.

| Chain, stride one | E32 | Four | Five | Direct gap |
|---|---:|---:|---:|---:|
| Six binary plaquettes, electric 3.5 and magnetic .01 | .018885 | .018886 | .018921 | .018952 |
| Six binary plaquettes, electric 2.5 and magnetic .1 | .186960 | .188785 | .189668 | .190808 |
| Six binary plaquettes, both 1.6 | 3.015944 | 1.198789 | 1.242261 | 3.137244 |

The fifth redraw controls the pass threshold better than the
second, with little gain in the slow strip. For a large gap the
constant coefficient caps the reported mass. The obstruction
suggests a different measurement in interacting models. For a
prospective slow reading, track the variance carried by almost
unpredictable innovations, measured relative to $D$, alongside
the weight above $1/2$. A bound on their mean alone cannot tell
the three-state example from a short diffusive step.
