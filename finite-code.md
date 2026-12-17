# A finite precision erasure channel on the low Wilson band

[Topology test](cleaning.md) · [Short-loop inverse](relative.md) · [Compression check](check_finite_code.py)

**Improvement over the limiting channel.** One can choose a
single finite precision for the **whole** low transfer band.
The error bound includes arbitrary entangled reference systems.
The polynomial exponents are not optimized. The noise is an
engineered local circuit, not a consequence of waiting in
Euclidean time.

## 1. Claim

Work on the finite SU(2) spatial torus of [cleaning §1](cleaning.md).
Let $N$ count links and let $K$ be the standard Wilson one-step
transfer with half the spatial action at each end, divided by
its largest eigenvalue. Use $0<\rho\le1$ and
$\mathcal L=1_{[\rho,1]}(K)\mathcal H$. Thus this includes
every excitation with energy in lattice units at most
$-\log\rho$. For $0<\epsilon<1/2$ put
$$
                  M=2+N+\beta+\rho^{-1}+\epsilon^{-1}.
$$
There is a bounded-depth random circuit of local gauge-invariant
unitaries, with random choices hidden, whose channel $\mathcal N$
satisfies on every input state $\sigma$ supported in $\mathcal L$
tensored with any reference
$$
 \left\|(\mathcal N\otimes 1)(\sigma)-
    \sum_\chi \tau_\chi\otimes
     \operatorname{Tr}_{\mathcal H}[(P_\chi\otimes1)\sigma]
                         \right\|_1\le\epsilon .               \tag{1}
$$
The $P_\chi$ are the eight flux projections and $\tau_\chi$
are fixed states in their respective sectors. The second channel
measures flux and prepares a state. The circuit depth and gate
diameters are independent of $M$. Its phase bins need at most
$C M^k$ intervals per trace for fixed constants $C,k$.
One may use smooth local gate functions of the links with
polynomially bounded first derivatives as described in §5.

The continuous Haar parameters in the rotation gates are still
allowed. This is a bound on trace resolution, not a finite
universal gate-set complexity bound.

In particular two inputs in the trivial character sector have
output trace distance (half trace norm) at most $\epsilon$.
The Wilson vacuum is in this sector. So are its images under
contractible loop operators, including after projection to
$\mathcal L$. The statement is about states following the
**same** channel, with no error record supplied to a decoder.

## 2. Two uniform estimates

All norms on wavefunctions use product Haar, with gauge-invariant
representatives. Denote maximal chordal link distance by $d$.
For $\psi\in\mathcal L$ write $\psi=K u$ with
$\|u\|_2\le\rho^{-1}\|\psi\|_2$. Put $F=K|u|$, so
$|\psi|\le F$ and $\|F\|_2\le\rho^{-1}\|\psi\|_2$.
For aligned configurations $x,y$,
$$
 |\psi(x)-\psi(y)|\le
       (e^{C\beta N d(x,y)}-1) F(x).                          \tag{2}
$$
Indeed $K$ has a pointwise positive integral kernel. The log
of its unintegrated weight changes by at most $C\beta$ per
changed link times the chordal change, by bounded plaquette
degree. Integration over temporal links preserves the ratio
bound. The same log bound holds for $F$ when nonzero. This
uses no spectral separation within the band.

For any fixed number $r$ of specified links the marginal
of $F^2 dU$ on those links has Haar density bounded by
$C_r(1+\beta)^{3r}\|F\|_2^2$. Condition on all other links,
integrate on a product ball of radius $c/(1+\beta)$ per link
around a maximizer, then integrate the other links. This also
bounds the corresponding unnormalized marginal of $|\psi|^2$.

## 3. Circuit and geometry of a cell

Use the rotations of [cleaning §1](cleaning.md) in three
successive direction groups. Write $H_h(x)$ for the resulting
map in the order of evaluation on wavefunctions, so a sample
wavefunction is $\psi(H_h(x))$. All parameters are independent
Haar. For every generic fixed $x$ the output $w=H_h(x)$ has
product Haar law: each direction is freshly uniform conditional
on everything so far. Thus for random Haar $x$, $x,w$ are
independent Haar. An intermediate configuration uses a subset
of the directions from $w$ and the rest from $x$. The frames
are equivariant under gauge transformations and flat twists.

Finally partition each short trace $Q_j$ in [relative §1](relative.md)
into intervals of width at most $\delta$. Independently apply
a random sign per interval for each $j$. Averaging gives exactly
$\sigma\mapsto\sum_C 1_C\sigma 1_C$ with $C$ the joint cells.
The sign gates use the same local supports as the phases in
[cleaning.md](cleaning.md), with bounded measurable functions
of a trace in place of linear phases.

**Choice of good sets.** Below, an arbitrarily small fixed
inverse power of $M$ can be obtained by choosing the preceding
powers sufficiently large. Constants can be absorbed by
increasing exponents since $M>2$.

1. For the initial point $x$ use the local polynomial tests
   $J$ in [relative §5](relative.md) at every star, and require
   absolute half trace at least $M^{-A}$ on three fixed
   fundamental winding loops. The latter traces have the
   one-link Haar law for Haar $x$. Taking the $J$ threshold
   also $M^{-A}$, the bad probability is at most
   $C N M^{-cA}$ by the sublevel estimate there.
   Denote the three winding signs by $\ell(x)\in G$, identifying
   signs with twists in the chosen cycles.
2. For every frame used on the path from $x$ to $w$, require
   the squared cross product of the two imaginary reference
   vectors at least $M^{-A'}$. This is a nonzero polynomial
   test on a fixed neighborhood. Under the measure
   $dx\,dh\,|\psi(w)|^2$ for a unit band vector, the intermediate
   bad probability is at most
   $C N\rho^{-2}(1+\beta)^{3r}M^{-c'A'}$ by the mixed
   configuration description and the marginal bound in §2.
   This also works for any partial ordering within a direction.
   On these good frames the Gram–Schmidt maps have Lipschitz
   constants bounded by a power of $M$, including for a second
   input sufficiently close to the good input. This follows
   directly by normalizing one vector and the cross product.
   There are just three sequential groups of dependent frames.
3. Given a desired large $B$, take $\delta=M^{-k}$ with $k$
   sufficiently large. Two initial good configurations in one
   cell can be aligned by vertex gauge and flat signs to within
   $M^{-B}$ on every link. This is the local semialgebraic
   inverse estimate of [relative §5](relative.md), with its
   small parameter set to $M^{-1}$. The compact neighborhood
   problems use only a fixed list of local geometries. Take
   $B>A+5$. The signs must be the twist
   $g=\ell(x)\ell(x')^{-1}$ because the error in each winding
   trace is at most $N M^{-B}$. If the intermediate frames
   on the first path are good, use the same $h$ on the second
   path and propagate the aligned error. The final alignment
   error is at most $M^{-B'}$ for any prescribed $B'$ by
   choosing $B$ large after $A,A'$. The second path need not
   be assumed good separately.

## 4. Compression and the reference system

Within every cell of positive probability $p_C$ the signs
$\ell$ are uniform by flat-twist invariance of Haar and of
the array. Hence
$$
 e_{C\chi}=p_C^{-1/2}1_C\chi(\ell(x))
$$
are orthonormal and have character $\chi$. Let $P$ be projection
onto their span. For a unit band vector of character $\chi$,
the loss of squared norm on projection after the random rotations
is the cellwise variance of
$\chi(\ell(x))\psi(H_h(x))$. Equivalently it is half the mean
squared difference at $x,x'$ independently drawn within the
same cell, with cells weighted by $p_C$ and with **shared** $h$.

On good initial points with at least one good intermediate
path, apply the alignment above and (2) from a good path.
The character cancels its twist. The contribution is at most
$C\rho^{-2}(e^{C\beta N M^{-B'}}-1)^2$ by the Haar output
marginals, using the sum of both $F^2$ if either path is used.
For bad initial points use the sum of both $|\psi|^2$ and
average in $h$ first. Each such conditional mean is one.
If both paths have a bad intermediate frame, charge each
$|\psi|^2$ to its own bad path using §3. This is why no
independence of the two paths is needed. Choose the powers so
the total loss is at most $\eta$, as small as $\epsilon^2/16$.
All maps and $P$ preserve the sectors, so the same estimate
holds for any superposition, then for any density matrix by
linearity. Cell dephasing preserves this loss since $P$
commutes with the cells. A reference system changes nothing
because the loss uses just the reduced input.

Here is a trace-preserving way to replace cell functions by
their constant representatives. Within $C$ and sector $\chi$
identify the wavefunction with a function on the quotient cell
by dividing by $\chi(\ell)$ and normalizing with the conditional
Haar measure. Trace out this common quotient coordinate, keeping
the eight character indices coherently, then embed the indices
as $e_{C\chi}$. For an input already dephased in $C$, the
constant quotient component contributes exactly $P\sigma P$.
All orthogonal components add a positive term of trace at
most $\eta$. Projecting alone costs at most $2\sqrt\eta$ in
trace norm by the gentle measurement inequality. Thus the
replacement costs at most $2\sqrt\eta+\eta$, also with a
reference.

After rotation averaging, the replacement is exactly the
channel on the right of (1), with
$\tau_\chi=\sum_C p_C |e_{C\chi}\rangle\langle e_{C\chi}|$.
Indeed for a rank-one block between characters $\chi,\chi'$
the partial trace integrates within $C$ the product of the
two rotated wavefunctions, with one conjugated, multiplied by
$\chi(\ell)\overline{\chi'(\ell)}$. At each fixed $x$ the
average of the wavefunction product over $h$ is their global
inner product, zero for different characters. For equal
characters the sign factor is one and the integral gives
$p_C$ times the inner product. This proves the assertion on
matrix units, hence also with an arbitrary reference. This
establishes (1).

## 5. Smooth implementation and limitations

Leave a margin in the preceding choice of $\eta$. Smooth each
random phase angle in strips of width $M^{-q}$ at the bin
boundaries, with $q$ large after $k$. The averaged rotated
configuration density is exactly Haar, and each $Q_j$ has a
bounded Haar density (each loop uses a fresh link once).
The unsafe probability is $O(N M^{k-q})$. For rotations, use
the identity below half the threshold on the squared cross
product and interpolate to the original rotation at the threshold
by a smooth scalar cutoff multiplying a chosen quaternion
logarithm of $h$ of norm at most $\pi$ in the local frame.
Dependence on link coordinates is smooth, with polynomial
derivative bounds. Each gate is still invertible and preserves
Haar since its frame and cutoff ignore the link being changed.

For fixed parameters the smoothed and original rotation maps
coincide on the good paths. Being measure-preserving bijections
modulo null sets, their images of the remaining set agree as sets
modulo null sets. The expected squared norm change of any band
vector is thus at most four times the weighted bad-path probability
of §3. The phase modification has the same bound with its own
unsafe probability, evaluated on the original rotation output.
Use the triangle inequality and the trace-norm bound by twice
the vector distance on pure inputs, including purifications,
to absorb both errors into the margin.

Polynomial resolution does not mean low injected energy. Even
one layer can rotate an extensive number of links by order-one
angles. Nothing here proves that the low band resists this
channel, that actual Wilson time evolution implements it, or
that any other regulator has the same constants.


[Finite check](check_finite_code.py). A cyclic base of 32 points
with eight characters and a reference qubit tests the partial
trace replacement, the projection loss and the trace distance
at five different bin widths. This checks the channel algebra
separately from the SU(2) frame tests. It does not validate
numerical values for the polynomial exponents.
