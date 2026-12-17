# When can a finite time record expose a soft sector?

[Proof map §3](proof-map.md#3-a-direct-euclidean-target-with-three-readings) ·
[Exact rational checks](check_horizon.py)

**Scope.** This is a one-observable transfer-spectrum test. It
uses a positive spectral measure, without imposing the other
Yang–Mills axioms. It tests how much follows from a finite
sequence of Euclidean correlations and all their linear
combinations. It makes no claim that the comparison spectra
are realizable Wilson theories.

With time step one, put $x=e^{-E}$ and
$$
   C_j=\int x^j\,d\mu(x)
       =\frac{(1-\epsilon)2^{-j}+\epsilon}{(1+j)^8},
          \qquad \epsilon=10^{-12},\quad j=0,1,2,\ldots .
$$
In energy variables take a gamma random variable of shape
eight and rate one. With probability $1-\epsilon$ add $\log 2$
to it, otherwise leave it alone. The positive edge is zero
and there is no atom at zero energy. The power eight gives a
rapidly decaying soft tail. This is an illustrative choice,
independent of the cutoff.

Test the proposed gap $\log 2$, so allowed positive energies
correspond to $0<x\le q=1/2$. An unknown vacuum contribution
permits an additional nonnegative atom at $x=1$.

| Information allowed | Last time through which an exact gapped match exists | Earliest final reading rejecting the proposed gap |
|---|---:|---:|
| Full sequence from time zero, known zero vacuum weight | 23 | 24 |
| Full sequence from time zero, vacuum weight unknown | 25 | 26 |
| Only test consecutive drop ratios against $q$ | — | 42 |

The last row uses $D_j=C_j-C_{j+1}$ and the first
$D_{j+1}>qD_j$, at $j=40$. The earlier rejections use
mixed tests. A rejection bounds the possible gap from above.
It does not prove that the gap is zero.

## A proof with finite matrices

For $M=C$ or $D$ define
$$
   L_n(M,s)=[q M_{i+j+s}-M_{i+j+s+1}]_{0\le i,j<n}.
$$
For $C$ the quadratic form integrates $x^s(q-x)p(x)^2$.
For $D$ there is an extra $1-x$ which kills the vacuum.
The [script](check_horizon.py) uses exact rational elimination.
All leading pivots through the indicated positive sizes are
strictly positive. Each negative case has a negative last pivot.

* $L_{12}(C,0)>0$ and $L_{12}(C,1)$ has a negative direction.
  The latter uses $C_{24}$ and excludes the proposed support
  when the vacuum weight is known to vanish.
* $L_{12}(D,1)>0$ and $L_{13}(D,0)$ has a negative direction.
  The latter uses $C_{26}$ and excludes the proposed support
  even with arbitrary vacuum weight.

**Why the earlier data really match.** For a measure $\nu$ with
positive definite degree-eleven Gram matrix, compress multiplication
by $x$ to polynomials of degree at most eleven. Its eigenvalues
are the roots of the monic degree-twelve orthogonal polynomial.
Indeed an eigenvector $p$ satisfies $(x-\lambda)p$ orthogonal
to this space, so each eigenvalue is a root and each eigenspace
has dimension one. For $\nu=\mu$ the eigenvalues are positive
and strictly below $q$ by the first positivity test. Use these
twelve roots as interpolation nodes. Division by the orthogonal
polynomial proves exact integration through degree 23. Each
weight is positive by integrating the square of its Lagrange
basis polynomial. This gives an actual gapped atomic match.

With vacuum allowed take $d\nu=x(1-x)d\mu$ instead. The
second positivity test again puts all twelve nodes strictly in
$(0,q)$. Include endpoints 0 and 1 with them. Division by the
degree-fourteen polynomial $x(1-x)p_{12}(x)$ now proves
exactness through degree 25 since the quotient has degree at
most eleven. Interior weights are strictly positive by testing
$x(1-x)$ times the square of the corresponding degree-eleven
interior Lagrange polynomial. For the endpoint weights use
$(1-x)p_{12}^2$ and $xp_{12}^2$ respectively.

A node at zero would require infinite energy. Move the left
endpoint to a small $h>0$, recomputing the orthogonal polynomial
for $(x-h)(1-x)d\mu$. Although this is a signed measure, the
finite Gram matrix remains invertible by continuity. Polynomial
coefficients, the simple interior roots, and interpolation
weights vary continuously. For sufficiently small $h$ all weights
remain positive, all interior nodes remain in $(h,q)$ and
polynomial division still proves exactness. This produces
a finite-energy gapped match with a vacuum contribution.
Each atomic law is realized on a finite Hilbert space with
diagonal transfer and vector entries equal to the square roots
of the weights. An unobserved vacuum may be appended as needed.

**Precision warning.** For the negative pivot at time 26,
normalize its coefficient vector to unit one-norm. The
signed margin divided by three is about $6.78\times10^{-30}$.
An absolute error smaller than that on every $C_j$ suffices
to preserve this witness, since the difference filter has
coefficient one-norm $2(1+q)=3$. This is a sufficient tolerance
for one witness, not a necessary precision for every method.

**Decision.** Use finite tests to falsify candidate inequalities
and to find poorly detected directions. No finite collection
of these moments can certify a positive edge here. At every
finite horizon a sufficiently high-order Gaussian quadrature
for the actual $\mu$ has nodes strictly in $(0,1)$ and supplies
some positive gap matching that horizon. Its gap may shrink
as the horizon grows. The required new input is an estimate
uniform in the dimension of the tests or in physical time.
