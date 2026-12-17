# E21. The periodic pairing test and one physical box

[Earlier pair swaps](replica.md) · [Equilibrium erasure](E20-common-neighbor.md) · [Ladder check](check_purity.js) · [Sources and scope](E21-reading.md)

**Proposal.** Test the ability to identify the correct pairing of
two independently sampled periodic configurations by observing two
opposite slices of each. The average error of a particular classifier
cannot prove the needed upper bound. We need a bound for the full laws.

**Status.** The following is a sufficient finite-lattice criterion,
adapted to four dimensions from the directional purity argument of
[Francescato, §3, December 17 draft](https://github.com/altair-veyr/su2-3d-lattice-gap/blob/main/paper-new-2026/paper.tex).
The underlying bootstrap is due to earlier work including OpenAI,
Grover and Sussman–Alpöge. No priority claim. The estimate on a
four-dimensional physical box remains open.

## 1. What to ask a probability calculation to bound

Fix a bare coupling. Assume a common positive periodic partition
function on all rectangular integer four-tori of interest, invariant
under permutations of the four sides. In every direction write it
as $\operatorname{Tr}T_\Sigma^n$ for the same rule assigning a positive
semidefinite transfer operator to the other three sides $\Sigma$.
Assume compactness, nonzero top eigenvalue and finite traces for
the powers used below. Use the full physical transfer including all
sectors. The pairing interpretation also uses a real symmetric
nonnegative integral kernel, as for the Wilson orbit transfer.
Use a consistent normalization in every direction.

Take even $s\ge16$ and $\Sigma=(2s,2s,2s)$. Sample opposite slices
of a periodic time circle of length $s$. Their density relative to
two orbit Haar measures is
$$
 J(x,y)=K(x,y)^2/Z_s,\qquad K=T_\Sigma^{s/2},\quad
 Z_s=\operatorname{Tr}T_\Sigma^s .
$$
Sample two independent copies. A fair hidden sign selects the correct
or exchanged assignment of the far slices. Thus
$p=J(x,y)J(z,v)$ and $q=J(x,v)J(z,y)$ are the two possible laws.
With $M=(p+q)/2$, the posterior mean of the sign given everything
is $b=(p-q)/(p+q)$, defined arbitrarily on the common null set.

Integrating the four kernels around a cycle gives
$$
 B=\int\sqrt{pq}=\frac{\operatorname{Tr} T_\Sigma^{2s}}{Z_s^2},
 \qquad 1-B=E_M[1-\sqrt{1-b^2}].
$$
Consequently $V/2\le1-B\le V$ for $V=E_M b^2$. For any complete
progressive reveal of the four records, $b_i$ is the corresponding
posterior martingale and
$$
 V=\sum_i E_M(b_i-b_{i-1})^2 .
$$
Begin with both near records, which alone give zero bias. The formula
extends to countably generated observations by bounded martingale
convergence. Information can localize in different steps under a
change of loop basis. A partial reveal lower-bounds $V$. Missing
relative orientations or center sectors can invalidate an upper bound.

**Sufficient test.** Either $1-B\le0.019$ or the stronger
$V\le0.019$ implies a transfer gap at least $1/s$ in lattice units
on **every** spatial rectangle with all sides at least $2s$, at
this coupling. The threshold is conservative.

## 2. Why three transverse directions still work

This section specializes the purity and common estimate of the
December 17 draft, giving the constants to check the extra direction.
Let $F(n;\Sigma)=\log\operatorname{Tr}T_\Sigma^n$ and
$D(n;\Sigma)=2F(n;\Sigma)-F(2n;\Sigma)$. Put
$x_i=(\lambda_i/\lambda_0)^n$ in decreasing order, $x_0=1$,
$R=\sum_{i>0}x_i$, $S_p=\sum_{i>0} x_i^p$ and
$d(r)=2\log(1+r)-\log(1+r^2)$. Thus
$D=2\log(1+R)-\log(1+S_2)$.

For $r\le .02$, $D\le d(r)$ implies $R\le r$. Indeed the purity
$e^{-D}$ is at most the largest normalized weight $1/(1+R)$,
first giving $R<1$. Then $S_2\le R^2$ and $d$ increases up to 1.
The initial bound $B\ge .981$ is sufficient since
$e^{-d(.01)}=10001/10201<.981$.

**Lengthen one transverse side.** Suppose a side is $2n$ and grows
to $2nq$ for $1\le q\le1+1/n$ with integer new length. Reading time
along that side and using monotonicity of the power-sum norm gives
$F(n;2nq,a,b)\le qF(n;2n,a,b)$. For the term with two equal sides
$2n$, rotation gives the same original transfer spectrum at power
$2nq$. Subtracting,
$$
 D(n;2nq,a,b)-D(n;2n,a,b)
 \le 2(q-1)\log(1+R)+\log\frac{1+S_2}{1+S_{2q}}
 \le 2(q-1)(r+r^2\log(1/r)).
$$
Here $S_2-S_{2q}\le2(q-1)\sum_{i>0}x_i^2\log(1/x_i)$, and
$x\log(1/x)$ is increasing up to $.02$. Interpret zero by continuity.
Since $d'\ge1.92$ up to $.02$ and $2(1+.02\log50)<2.16$,
the new parameter can be taken as $r(1+9/(8n))$ provided it
stays at most $.02$.

**Lengthen time.** If $n'=qn\ge n$ is an integer, the same
spectrum gives $D(n';\Sigma)\le d(r^q)$ whenever $D(n;\Sigma)\le d(r)$.
For completeness put $C=(1+r^2)/(1+r^{2q})$. The function
$f(x)=x-Cx^{2q-1}$ increases on $[0,r]$ since
$$
 \log((2q-1)Cr^{2q-2})\le
 2(q-1)[1-(1-r^2)\log(1/r)]\le0
$$
for $0<r\le.02$. Therefore $S_2-CS_{2q}\le r f(r)=C-1$.
In $e^{D(n)}-1=2\sum_{i<j}x_ix_j/(1+S_2)$ every product is
at most $r$. Hence
$e^{D(n')}-1\le r^{q-1} C(e^{D(n)}-1)\le e^{d(r^q)}-1$.

**Grow the rectangle.** Start at $r_s=.01$. For each $n$ bound
$D(n;\Sigma)\le d(r_n)$ for all side triples in $[2s,2n]^3$.
Clip each target side above $2n$ to $2n$, apply the transverse
bound up to three times, then the time bound once. It suffices to set
$$
 r_{n+1}=\left[r_n(1+9/(8n))^3\right]^{1+1/n}.
$$
Indeed
$$
 -\log r_n/n\ge
 \log(100)/s-(27/8)\sum_{j=s}^{n-1}j^{-2}
 \ge [\log(100)-(27/8)(1+1/s)]/s>1/s .
$$
For the intermediate bound, use
$\sum_{j=s}^{n-1}j^{-2}\le(1+1/s)(1/s-1/n)$
by telescoping. This yields
$-\log r_n\ge \log(100)+(n/s-1)[\log(100)-(27/8)(1+1/s)]$.
Thus $r_n\le .01$ and even three transverse steps stay below $.02$.
For each fixed rectangle choose $n$ covering all its sides. Then
$(\lambda_1/\lambda_0)^n\le R\le r_n\le e^{-n/s}$, as claimed.

**Continuum caveat.** One needs such boxes at each cutoff with
$a s\le T_*$ in physical units and side lengths compatible with the
construction. Passing the estimate to the intended vacuum sector,
observables and infinite-volume limit still needs justification.
A fixed lattice parameter, a single box on one cutoff, or a calculation
on a reduced sector alone will not do.

## 3. What the pilot actually measures

[Run the diagnostic](check_purity.js) with Node.js. It uses the three
free $\mathbb Z_2$ plaquettes and both couplings $\log3$ from
[E20](E20-common-neighbor.md), now with **periodic** time. This is
a small control outside the four-dimensional theorem. Integer power
sums give exact purity fractions. The posterior variances are enclosed
by summing integer lower and upper approximations to each rational
term. Rounded displays follow.

| Time circumference | $1-B$ | $V$ | Share of $V$ seen by perimeter first |
|---:|---:|---:|---:|
| 2 | 0.05375437 | 0.06580266 | 88.7% |
| 4 | 0.00054577 | 0.00102933 | 61.0% |
| 6 | 0.00000561 | 0.00001122 | 57.6% |
| 8 | 0.0000000602 | 0.0000001205 | 63.6% |

The perimeter is the product of all three signs. Internal links
cancel. Both near slices are known, and one reads this one sign on
**each** far slice. The share is $E b_1^2/V$. At circumference four
this reveal gives 60–62% by the exact inequalities in the script.
A single end plaquette first gives about 31%. This does not show that
perimeters suffice at larger sizes.

The same script checks an alternative upper bound over all 168 ordered
linear bases. Given near records $x,z$, write $P_x,P_z$ for the two
far conditional laws, and $A$ for their affinity. Then $B=E A^2$.
For each prefix $h$ write $p_h=P_x(h)$ and $q_h=P_z(h)$.
Let $L_h$ be one minus the affinity of the two next-symbol laws at $h$.
Telescoping over prefixes gives
$$
 1-A^2=(1+A)\sum_h\sqrt{p_hq_h}\,L_h
 \le\sum_h(p_h+q_h)L_h.
$$
The last expression averaged over near records ranges from
0.00054686 to 0.00055570 at circumference four. The variance
decomposition helps locate predictive loops. At this small size the
whole upper bound changes only slightly with basis.

## 4. The next calculation

On a non-Abelian block expose first the flux labels and selected
perimeter traces, then relative orientations, then all remaining
independent holonomies modulo simultaneous conjugation. Compare the
unexplained increments after each stage as the mesh is refined at
fixed physical dimensions. For a proof one needs an upper bound on
the **sum** of the remaining increments. A lower bound from a trained
decoder would be useful to reject a proposed box size.

There is a reason to keep this as a separate route from E20. For
independent binary channels of correlation $1/2$, a common neighbor
exists linkwise and hence for every product. Yet the normalized
single-channel transfer with eigenvalues $1,1/2$ has periodic purity
$(1+2^{-2s})/(1+2^{-s})^2<1$ at any fixed $s$. Raising this to the
number of channels sends it to zero. The purity test charges the
number of surviving modes as well as the slowest one.
