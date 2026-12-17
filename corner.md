# A tuned corner in the four-dimensional Wilson box

[Map](proof-map.md) · [Replica criterion](replica.md) · [Collar test](collar.md) · [Checks](check_corner.py)

Can adversarial exteriors violate the end test? **Yes at weak
coupling in a restricted growing-box regime.** One can force a
shared SU(2) direction with end correlation tending to one. The
end readings are bounded and can be completed to ordinary Wilson
loops. For the very same construction there is an exact
factorization at all couplings. It shows that the extra direction
is lost across a fixed physical buffer at logarithmic running.
The remaining, rotation-invariant channel is uncontrolled.

## 1. Make one line free to rotate

On a large torus take the cube of link midpoints
$(-1/4,n+1/4)^4$, $n\ge4$. It contains exactly the internal
edges of the vertex box $[0,n]^4$. A neighborhood of the
placement has the same property. The cut is along coordinate
zero and hides the middle eighth. No pin is present. Write
$s(U)=\operatorname{Re}U$ in unit quaternions.

Every plaquette meeting both the box and the exterior has
exactly one free link. For each boundary edge $e$ the exterior
therefore supplies $k_e$ fields, one for each containing wall,
with potential contribution up to a constant
$$
               -\sum_{j=1}^{k_e}s(U_e V_{ej}^{-1}).
$$
The coupling $\beta$ multiplies the potential in the density.
The $V_{ej}$ can be set independently. Put all links crossing
outward equal to one and prescribe the parallel copy of $e$
one unit outward. Each such exterior link is used by exactly
one mixed square. Purely exterior squares have no effect on the
conditional law.

Take the line $x_i=(i,0,0,0)$ for $0\le i\le n$.
Call its edges $C_i$ oriented forward, and the three free edges
from each $x_i$ into the transverse directions the spokes.
Set all fields to one **except on the spokes**. On each spoke
make the vector sum of its fields zero. An ordinary spoke has
two fields, so use $1,-1$. An endpoint spoke has three fields,
so use the three cube roots of unity in one quaternion circle.
These are exterior data on the original lattice.

The interior action, up to an additive constant, is now
$$
 S=\sum_{p\ {\rm internal}}(1-s(P_p))+
       \sum_{e\ {\rm not\ a\ spoke}} k_e(1-s(U_e)).
$$
In particular the line carries field strength three. The entire
law is unchanged by left multiplication of **all** spokes by
one common quaternion and conjugation of all line links by it.
This is the ordinary gauge change on the line for the internal
squares, and it preserves the remaining fields. Each spoke is
therefore Haar marginally.

## 2. A near-perfect end prediction

Let $R_i$ be the spoke in direction 1. Its half trace in this
frame is the half trace of a loop through its outward parallel
copy in direction 2 with the corresponding field chosen to be
one. This gives a gauge-invariant reading of the end plus its
known exterior. Take spokes $R_i,R_j$ on the facing slices of
the two exclusive ends. Write $g=j-i=n/8+O(1)$. For each
intervening unit square the link parallel to $C_i$ one unit
inward has field strength at least two. The Euclidean quaternion
triangle inequality around these squares gives
$$
               |R_i-R_j|^2\le 6g S .
$$
Indeed the three errors per step are the distances from one of
the line edge, its parallel copy and the square holonomy. Their
squares are twice the corresponding Wilson deficits.

Common left invariance and the Haar second moment yield
$$
 \operatorname{Corr}(s(R_i),s(R_j))
     = E s(R_iR_j^{-1})
     \ge 1-3g E S .
$$
For $\beta\ge2$, $ES\le Cn^4\log(\beta)/\beta$ uniformly in
the surrounding volume. With probability Haar reference,
restrict every free link to a ball of radius $\beta^{-1/2}$
at one. The log partition function is then at least
$-Cn^4\log\beta$ by the product rule and the ball volumes.
The relative entropy of the Gibbs law to Haar is nonnegative,
giving the assertion.

Thus for $n^5\log\beta=o(\beta)$, including fixed $n$, the
maximal end correlation tends to one. This defeats every
replica cycle bound below one in that regime. At each such
finite lattice, continuity and full support give an open set
of bad exteriors once the threshold is crossed. In fact if
the sum of the changes in all field vectors is $o(1/\beta)$,
the ratio of the two normalized conditional densities tends
uniformly to one. This tolerance may shrink very rapidly.
The calculation does not disprove the criterion at physical
side $n\asymp 1/a$, $\beta\asymp\log(1/a)$.

## 3. A color scramble exact at every coupling

Gauge fix the line vertices using the spokes $R_i$ as a
forest. Use coordinates $R_i$ and the remaining transformed
links $Z$. In particular $H_i=R_i^{-1} C_i R_{i+1}$ belongs
to $Z$. The internal plaquette action and every non-line
field now depend only on $Z$. Given $Z$, change from
$(R_0,\ldots,R_n)$ to $(R_0,C_0,\ldots,C_{n-1})$ by
$$
                    R_{i+1}=C_i^{-1}R_i H_i.
$$
Both transformations preserve product Haar, by invariance
and the triangular recursion. The result is the exact product
of the $Z$ law, one independent Haar $R_0$ and independent
$C_i$ of density proportional to $e^{3\beta s(C_i)}$.
The same factorization works with arbitrary fields elsewhere
off the line and off the canceled spokes.

Use the facing indices $i,j$ above. Grant the left end all
$Z$ variables for its links, $R_i$ and the line increments
strictly to the left of $i$, and do the symmetric construction
on the right. If a cut includes a crossing line edge, move the
facing index by one toward the middle and grant the extra slice
on that side. The gap still has $g=n/8+O(1)$ independent
increments between the two retained frames. The enlarged
ends recover the actual ones. The private increments carry
no shared information since $R_i$ is Haar independently of
the full increment list and $Z$, and only the intervening
increments occur between $R_i$ and $R_j$.

Denote the two retained $Z$ data by $Z_L,Z_R$. Given the full
$Z$, the channel between the frames is a central random walk
of $g$ steps followed by right multiplication by the known
product of the $H$ links. On representation dimension $d$
the singular value is at most
$$
           \lambda_d^g,\qquad
           \lambda_d=I_d(3\beta)/I_1(3\beta)
$$
by the SU(2) character formula. Conditional on $Z_L,Z_R$ alone
this is a mixture of such right rotations. In particular the
nonconstant frame channel has norm at most
$\sup_{d\ge2}\lambda_d^g\le e^{-cg/(1+\beta)}$ by
[the single-rotation bound](rotations.md#2-one-group-cannot-encode-an-exact-rotation).
The bound still holds with coefficients depending on the
corresponding $Z$ end by conditional Cauchy–Schwarz. Constant
and nonconstant frame sectors do not mix. Thus the maximal
correlation of the enlarged ends is at most the larger of the
$Z$-only maximal correlation and this frame bound.

**Cycle control.** Let $Z_m^{\rm rest}$ denote the normalized
replica cycle of $Z_L,Z_R$, using [replica.md §2](replica.md#2-a-finite-cycle-of-conditional-replicas).
Then the actual end cycle satisfies
$$
 Z_m^{\rm actual}\le Z_m^{\rm rest}
     \left(1+\sum_{d\ge2}d^2\lambda_d^{2mg}\right).             \tag{1}
$$
Enlarging both ends increases the Schatten norm by the
compression inequality. In the enlarged integral first fix all
the $Z$ end values around the cycle. The remaining integral is
the trace of an alternating product of conditional frame kernels
and adjoints on Haar space. Each preserves constants, is block
diagonal by representation dimension and has block norm at most
$\lambda_d^g$. Bound the absolute trace in dimension $d$ by the
block size $d^2$ times the product of the norms. The remaining
weight on the $Z$ values is nonnegative and integrates to
$Z_m^{\rm rest}$. This proves (1), including for mixtures of the
right rotations.

By Plancherel the sum with exponent two including the constant
mode is at most $C(1+\beta)^{3/2}$ using the one-step maximum
density bound. The nonconstant sum in (1) is therefore bounded
by $C(1+\beta)^{3/2}e^{-c(2mg-2)/(1+\beta)}$. It vanishes at
physical scaling for every fixed $m$. This is a **relative**
bound. It gives no upper bound on the rest cycle itself.
No general exteriors or nonzero residual spoke fields are
covered by this exact factorization.

## 4. Checks

Run `python3 -B -W error check_corner.py`. It enumerates the
mixed plaquettes and their exterior controls, verifies the
coordinate change on random noncommuting links, and evaluates
the first frame harmonic and the excess factor in (1).
The numerical cycle sums use a finite Bessel cutoff. The
analytic bound above handles all harmonics.
