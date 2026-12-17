# Which SU(2) operations can survive every local error?

[Map](proof-map.md) · [Orbit reconstruction](relative.md) · [Maxwell test](softcode.md) · [Checks](check_cleaning.py)

**Finite result.** For the full gauge-invariant Hilbert space
on a cubic spatial torus, an operation approximately commuting
with every layer of a specified set of local errors is close to
a linear combination of the eight flat center twists. The bound
is independent of volume and of the Wilson coupling. On the
vacuum flux sector this leaves only scalars.

**The important price.** The same operator must work through the
errors, including on states outside a proposed low-energy code.
Ordinary erasure correction permits recovery tailored to the
erased region. Low energy alone is not known to give the stronger
property. The error layers can act at a positive density of sites,
with arbitrarily sharp dependence on the configuration.

## 1. Statement

Use $\mathcal H=L^2(SU(2)^{\rm links},dU)^{\rm gauge}$ with
product probability Haar on a finite spatial three-torus with
each side at least five. Let $Z_g$ be pullback by a flat sign
twist, $g\in G=H^1(\mathbb T^3;\mathbb Z_2)$. Different sign
representatives of the same class act identically. Write
$\mathcal Z=\operatorname{span}\{Z_g:g\in G\}$. This is an
abelian algebra. Its eight minimal projections measure the
characters of $G$, the global electric center fluxes.

Use two types of gauge-invariant unitaries.

* **Phase gates.** Multiply by $\exp(i t Q_j)$, $t\in\mathbb R$,
  where $Q_j$ is a square or a neighboring pair trace from
  [relative §1](relative.md). All these gates commute.
* **Link rotations.** For a positive link $e$ in direction $i$,
  at its tail use the two squares in the transverse $jk$ plane
  going along $(j,k)$ and $(-j,k)$ first, with $j,k$ the other
  axes. Their imaginary vectors define a frame $F_e\in SO(3)$
  by Gram–Schmidt and a cross product. Noncollinearity holds
  almost surely by the free outer links. Use any measurable
  convention on the null set. For $h=(h_0,\mathbf h)\in SU(2)$,
  replace $U_e$ by $(h_0,F_e\mathbf h)U_e$ and take the unitary
  pullback. The frame transforms by the adjoint at the tail,
  ignores all direction-$i$ links, and is invariant under flat
  twists. Hence the map respects gauge orbits, preserves Haar,
  and commutes with all $Z_g$. Rotations on distinct direction-$i$
  links commute even if they read common transverse links.

A layer here is a product of error gates with disjoint small
supports. Fix once and for all a partition of the phase gates
into such layers, then a partition of the rotations separately
for each direction. One may insist on any fixed separation
between supports by adding colors. The number $D$ of layers is
bounded by an absolute constant for fixed separation: there are
boundedly many gate types per site and bounded conflict degree.
Each occurrence has its own parameters, including the identity.
Write $\mathcal U_j$ for the permitted products on layer $j$.

For any bounded operator $X$ on $\mathcal H$,
$$
 \boxed{\quad \operatorname{dist}_{\rm op}(X,\mathcal Z)
   \le \sum_{j=1}^D \sup_{U\in\mathcal U_j}\|[X,U]\|_{\rm op}.
        \quad}                                                   \tag{1}
$$
In particular the exact commutant is $\mathcal Z$. It suffices
to use just these gates. Enlarging to all bounded local physical
errors supported in contractible patches gives the same exact
commutant: any flat twist has a gauge-equivalent representative
avoiding a given patch. Here locality means an operator on the
patch links tensored with identity before restriction to the
gauge-invariant subspace.

## 2. Proof by two averages

First average conjugation of $X$ by the product of **all** phase
gates with independent parameters uniform in $[-T,T]$. Take a
weak operator limit along a subnet as $T\to\infty$. Boundedness
gives compactness, and translating any one parameter has vanishing
boundary cost at each fixed finite lattice. The limit $Y$
commutes with all the phase groups and hence with the multiplication
algebra of the joint trace array. Its distance from $X$ is at most
the sum of the phase-layer defects by telescoping and weak lower
semicontinuity. This use of arbitrarily large parameters avoids
a precision assumption. It gives no normal trace-preserving
projection onto a continuous diagonal.

By [relative §1](relative.md), the joint array separates spatial
orbits almost surely modulo $G$, which acts freely there. The
eight lifts have uniform conditional Haar weights by symmetry.
Choose a measurable ordering by the three signs of the fundamental
winding traces. Thus $\mathcal H$ is a direct integral of eight
dimensional fibers over the array. Within each fiber the twists
act by regular permutations. Operators commuting with every scalar
multiplier are measurable matrix fields (apply the scalar
multiplication commutant to each entry). Read the eight entries
of each row along its eight translates to obtain
$$
                     Y=\sum_g M_{f_g} Z_g,
$$
where $f_g$ are bounded gauge-invariant functions on the full
configuration space. The coefficients need not be constant on
a fiber.

Now average conjugation of $Y$ by all link rotations in one
direction with independent Haar parameters. Since these maps
commute with $Z_g$, this acts on each $f_g$ by integration over
all the links in that direction, holding the others fixed. The
frame does not affect the Haar integral. Repeat for the other
two directions. Each integration is the ordinary product Haar
conditional expectation, even though the frame definitions
change. The resulting operator is
$$
                  Z=\sum_g (\int f_g\,dU) Z_g\in\mathcal Z.
$$
The rotation averages are contractions in operator norm. Compare
their product applied to $Y$ and to $X$, then telescope the
product applied to $X$ against $X$ itself. This charges each
original layer defect once and proves (1). All twists commute
with every gate, giving the reverse inclusion for the commutant.

## 3. A version on error states generated from the vacuum

Let $\Omega$ be the normalized finite-volume Wilson transfer
ground state. The strictly positive kernel has a unique positive
ground state. The transfer commutes with the twists by flatness
and simultaneous twisting at both ends of a time step, so
$Z_g\Omega=\Omega$. Thus for any $v\perp\Omega$,
$\langle v,Z\Omega\rangle=0$ for all $Z\in\mathcal Z$.
The same vanishing holds between orthogonal vectors in any
one flux sector.

The following weaker requirement already suffices for a
contradiction to a robust logical flip. Number the layers in
the order they act on a ket in the final conjugation
$W^* X W$. Thus a word $W=U_D\cdots U_1$ acts by rotations
first, then phases, in the reverse order of the averaging maps
in §2. Write $W_0=1$, $W_j=U_jW_{j-1}$. For a unit
$v\perp\Omega$,
$$
 |\langle v,X\Omega\rangle|
 \le\sum_{j=1}^D\sup_{U_1,\dots,U_j}
                  \|[X,U_j]W_{j-1}\Omega\| .                   \tag{2}
$$
Indeed the averages of $W^* X W$ have the weak limit $Z$ above.
The fixed rotation averages are weakly continuous on bounded
sets here: integrate matrix coefficients against the compact
parameter groups, or use their trace-class preadjoints.
Telescope each word on $\Omega$ and use the triangle inequality.
Neither $X$ nor the recovery can change with the word. One can
also replace the sum of suprema by the lower limit of the
mean sum of these norms along the converging averages.

In particular if $X\Omega=v$ for a unit orthogonal vector, one
layer on some reachable state has commutator norm at least
$1/D$ in supremum. The conclusion holds for a slow excitation
just as for a fast one. A truly invisible **global** operation
can distinguish flux sectors, but cannot encode an invisible
qubit inside the vacuum sector. The eight twists are a
commutative algebra, not eight independent qubits.

## 4. Two pitfalls for a proof of the mass gap

**Individual errors.** Replace layers by single gates with no
budget for their number. Let $X$ multiply by the average of $N$
vertex-disjoint square half traces. A unitary supported on one
bounded patch has commutator norm at most $2C/N$ where it
touches at most $C$ of the chosen squares. Yet the multiplier
has distance one from $\mathcal Z$. In the trivial character
sector it has essential range $[-1,1]$ because disjoint Haar
squares realize values near both endpoints and the function
itself is center invariant. A volume-independent single-gate
version of (1) is false.

**Changing the recovery.** For a code projector $P$, the usual
Knill–Laflamme test for erasure of a region controls
$P A P-c(A)P$ for all operators $A$ on that region. It does
not bound $[X,U]$ on states already changed by other error
layers. Even an exact code may use a different representation
of the logical operation after each erasure. The elementary
four-qubit example in [check_cleaning.py](check_cleaning.py)
illustrates this quantifier problem. The [Maxwell example](softcode.md)
shows why even very good local indistinguishability for soft
signals does not establish topology.

**Remaining question.** Does persistence imply a compatible
action on the disturbed states in (2), or can one rule out
the required layer defect by another Wilson-specific estimate?
Low energy controls physical time translation. These layers
include sharp phases and Haar rotations which can take a
vector far above the low-energy sector. No such bridge is
proved here. The finite theorem concerns SU(2) and this spatial
torus. It cannot be used to infer a gap from the absence of
nontrivial center charge in a different group.

## 5. Operational version: what can any decoder recover?

[Finite precision on a whole low band](finite-code.md) gives
a uniform variant of this result.

The order of the layers matters. On **states**, first perform
the link rotations with independent Haar parameters, in the
reverse of their averaging order in §2. Then apply the commuting
phases with independent uniform parameters on $[-T,T]$. Forget
all parameters. Write $\mathcal N_T$ for this channel and $P_\chi$
for the eight character projections of the flat twists. Its
depth is bounded independently of the lattice size. Its phase
bandwidth $T$ will tend to infinity at each fixed finite lattice.

For **any fixed pair** of trace-class states,
$$
 \lim_{T\to\infty}\tfrac12
 \|\mathcal N_T(\rho)-\mathcal N_T(\sigma)\|_1
 =\tfrac12\sum_{\chi}
       |\operatorname{Tr}P_\chi(\rho-\sigma)|.                  \tag{3}
$$
Thus the optimal binary discrimination advantage is governed
exactly by the classical flux distribution in this limit. The
random errors preserve that distribution at every $T$.
There is no blind quantum decoder that can undo the limiting
loss by changing with $T$.

**Proof in trace norm.** Let $R$ be the rotation channel on
states and $D_T$ the phase channel. Denote by $\mathcal B$
the bounded operators commuting with all phases. For any
trace-class $A$ annihilating $\mathcal Z$ under trace pairing,
$R(A)$ annihilates $\mathcal B$, since §2 gives
$R^*(\mathcal B)\subset\mathcal Z$.

The preannihilator of $\mathcal B$ is the trace-norm closed
linear span of $B-U B U^*$ over trace-class $B$ and phase
products $U$. Indeed its displayed generators annihilate
$\mathcal B$. Conversely any bounded functional on trace class
annihilating all the generators is a bounded operator commuting
with all those $U$, so separation proves the assertion.
$D_T$ kills each generator in trace norm in the limit by
translation of the parameter box. Trace-norm contraction and
density therefore give $\|D_T R(A)\|_1\to0$. This argument
does not pass a varying decoder through a weak limit.

Choose a fixed density matrix $\tau_\chi$ in each flux sector.
For any fixed trace-class input $A$ this proves
$$
 \left\|\mathcal N_T(A)-
 \sum_\chi\operatorname{Tr}(P_\chi A)\mathcal N_T(\tau_\chi)
                                      \right\|_1\to0 .          \tag{4}
$$
The prepared states on the right are supported on orthogonal
sectors. Apply (4) to the difference of the inputs to get (3).
No convergence of the prepared states themselves is necessary.

**Quantum information.** On any fixed finite-dimensional code,
(4) holds uniformly even with a reference system. Expand in the
finitely many code matrix units. Each reference block of an
input of trace norm one has trace norm at most one. Thus the
error is at most the code dimension squared times the largest
matrix-unit error. The comparison channel measures a classical
label and prepares a state. After any recovery the reference
and output are separable up to vanishing trace-norm error.
For a maximally entangled input of code dimension $d$ the
overlap with that same maximally entangled state after recovery
is at most $1/d+o(1)$, by the product-state overlap bound.
Inside a single flux sector the comparison is a constant channel,
so the bound improves to $1/d^2+o(1)$. In particular even a
classical bit within the neutral sector becomes unreadable.

**Interpretation.** Equation (3) is about simultaneous survival
through a sequence of layers covering the system with no record
of the errors. It does not apply to erasing one known patch, or
to channels with flags revealing each unitary. It does not
supply a phase bandwidth uniform over codes, couplings or
volumes. It is an operational way to identify the missing
input: preservation of distinguishability under these errors,
or an energy-controlled replacement for them. There is no
identification of $\mathcal N_T$ with Euclidean time evolution.
