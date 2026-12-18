# E53. Testing the sector hypotheses and reversing the replica order

[E52 comparison](E52-rotor.md) · [E50](E50-helicity.md) · [Claude's review](independent/14-review-e49-e51.md)

## 1. Purity monotonicity fails on an actual E50 rectangle

Use a periodic O(3) row of width $W$ and time extent $H$. Let
$p_\ell(H)=Z_\ell(2H)/Z_\ell(H)^2$ per magnetic substate as in E52.
For positive integer $t$, define
$$
 b_\ell(t)=[z^\ell]\left(\sum_{j\ge0}
                     \frac{z^j}{[(2j+1)!!]^t}\right)^W .
$$
Then
$$
       \lim_{\beta\downarrow0}p_\ell(H)
                        =b_\ell(2H)/b_\ell(H)^2.             \tag{1}
$$

Indeed the temporal bond operator on a normalized sphere has
degree-$j$ eigenvalue $i_j(\beta)$ (modified spherical Bessel),
with leading term $\beta^j/(2j+1)!!$ by Legendre integration.
On the product row call the temporal operator $D$. The spatial
multiplier $V$ lies between $e^{-\beta W}$ and $e^{\beta W}$.
The symmetric transfer $D^{1/2}VD^{1/2}$ thus has eigenvalues
within those factors of the corresponding $D$ eigenvalues by
min-max inside every total spin. At fixed $W,t$ these factors
go to one, including for the traces of powers. To contain total
spin $\ell$ a tuple needs $\sum j_i\ge\ell$. At equality its
highest spin occurs once. All larger degrees are lower order in
the trace by absolute convergence (the Bessel series at fixed
positive argument dominates, including the product dimensions).
This proves (1). No claim about magnons is required.

Here are strict increases at small positive coupling, certified
by [rational arithmetic](check_rotor.py) and continuity.

| Width | Time | Consecutive sectors | First limit | Second limit |
|---:|---:|---:|---:|---:|
| 3 | 4 | 2 → 3 | .265622 | .343296 |
| 4 | 4 | 3 → 4 | .135297 | .164032 |
| **8** | **4** | **6 → 7** | **.006179** | **.006373** |

The last row has $W=2H$ as required in E50. It refutes monotonicity
at every coupling. This example has low stiffness. It leaves open
the large-stiffness region and a favorable **weighted** covariance.
Even if $p_0$ dominates every other $p_\ell$, that alone cannot
determine the covariance sign.

## 2. Widths 3 and 4 at finite coupling

[Transfer code](check_strip.py) · [All cutoffs, including unstable ones](strip_spectra.txt)

The code uses the continuous spherical-harmonic basis, retaining
tuples with total degree at most $K$ and magnetic sum zero. Rotation
invariance gives one magnetic-zero state per copy of each integer
spin. Within every tuple we diagonalize $J_-J_+$ to identify
$\ell(\ell+1)$. The spatial generator $X=\sum n_i\cdot n_{i+1}$
is built from exact angular recurrences for multiplication by
$z$ and $x\pm iy$. We check symmetry and the residual for
invariance of each spin subspace. Split by inversion parity.
Exponentiate the projection of $X$ at $K$, then project the
result to total degree at most $k\le K$, sandwich by $D^{1/2}$
and diagonalize. Common positive scalars cancel. This preserves
SO(3) but has **two truncation errors**. The numerics below are
diagnostics, without certified error bounds.

At $\beta=1$ define $E_\ell=-\log(\lambda_{\ell,\max}/
\lambda_{0,\max})$. The following are consecutive slopes
$\Delta E/\Delta[\ell(\ell+1)]$ through spin four. The slopes
are a stronger test of concavity than just $E_\ell/x_\ell$.

| $W$ | $K,k$ | 0 → 1 | 1 → 2 | 2 → 3 | 3 → 4 |
|---:|---:|---:|---:|---:|---:|
| 3 | 12,10 | .329040 | .239867 | .198448 | .172524 |
| 3 | 16,14 | .329040 | .239867 | .198448 | .172524 |
| 4 | 9,9 | .300677 | .212118 | .174319 | .151627 |
| 4 | 10,8 | .300697 | .212063 | .174357 | .151435 |
| 4 | 11,9 | .300689 | .212067 | .174339 | .151448 |

The corresponding purities through spin four at the largest listed
cutoffs are

| $W,H$ | $p_0$ | $p_1$ | $p_2$ | $p_3$ | $p_4$ |
|---|---:|---:|---:|---:|---:|
| 3,3 | .99814 | .82278 | .79392 | .77746 | .75609 |
| 4,2 | .92572 | .38849 | .29690 | .26524 | .24883 |
| 4,4 | .99918 | .85018 | .83326 | .82318 | .81106 |

**The thermal and ground profiles separate.** For $W=4,H=2$
at $\beta=1$ the E52 slopes are
$$
 u=(.36380,.38926,.33875,.29842),\quad
 v=(.58088,.42287,.34815,.30241).
$$
Thus the hot profile fails concavity at the first step. But
$s=(.38926,.38926,.33875,.29842)$ using the unrounded suffix
maxima lies between them. The E52 comparison survives on this
prefix. At $\beta=1.5$ the same test passes on the prefix.
For $W=3,H=3,\beta=2$ the first hot slope
$.30846$ is below the second $.31607$, and the first cold
slope computed from $v_1=u_1-\tfrac14\log(p_1/p_0)$ still
allows these two. No finite prefix establishes the full comparison.
Rows with $W=3,H=1.5$ in the output are formal powers of a positive
operator, not classical finite tori.

**Cutoff warning.** At $W=4,\beta=2$ the last digits and some slope
orderings still move with the projection. At $\beta=4$ even the
first ground slope can become negative at an odd cutoff, violating
the ordering of the continuum-spin transfer's positive top state.
Those rows cannot support a concavity or purity verdict.

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B -W error check_rotor.py
python3 -B -W error check_strip.py 3 12 6 8 10 12
python3 -B -W error check_strip.py 3 16 10 12 14
python3 -B -W error check_strip.py 4 9 5 7 9
python3 -B -W error check_strip.py 4 10 6 8
python3 -B -W error check_strip.py 4 11 6 8 9
~~~

## 3. Widening in the fixed-size limit

The perpendicular identity in Neon's note is E50 (2). The parallel
twist quotient with angle $\alpha/2$ in each denominator gives
E50 (3) on differentiating. Away from zero the latter involves
unitary insertions and need not be a density-matrix purity.

Write $A=K(L,L)-K(L,2L)$ with E50's normalization, so a
positive **gain** on widening means $A<0$. For every fixed
$L\ge2$ we obtain a conservative bound
$$
        -.018<\lim_{\beta\to\infty} A < 0.                    \tag{2}
$$
The quantifier is important. This is no bound on $A$ at arbitrary
temperature.

For $x=\sin^2(\pi j/L)>0$, $a=[x(1+x)]^{-1/2}$ and
$\gamma=2\operatorname{asinh}\sqrt x$, averaging
$(x+\sin^2(\pi k/M))^{-1}$ over $k$ gives $a\coth(M\gamma/2)$
by summing the Poisson kernel. Its negative derivative in $x$
gives the squared denominator. Thus in $2d+S$ of E50, the
contribution per horizontal frequency before dividing by $L$ is
$$
 F_M(x)=
 \left[2xa+\frac{x(1-x)(1+2x)a^3}{2}\right]\coth(M\gamma/2)
       +\frac{M(1-x)}{2(1+x)}\operatorname{csch}^2(M\gamma/2).
$$
The zero horizontal frequency contributes zero. Therefore
$-\lim A=\sum_{j>0}(F_L-F_{2L})/(3L)$ is positive and bounded
by replacing $F_{2L}$ by $F_\infty$. The fixed-$L$ saturation
error is $O_L((1+M)e^{-\gamma_1 M})$ with
$\gamma_1=2\operatorname{asinh}(\sin(\pi/L))$, not an exact
$2\pi/L$ exponent. No interchange of ground-state and low-temperature
limits is needed.

For $L\ge4$ the bracket divided by $L$ is at most
$2/L+9/(16L\sqrt x)\le1$ since $L\sqrt x\ge2$. The second
coefficient divided by $L$ at $M=L$ is at most $1/2$. Put
$j_*=\min(j,L-j)$ and $w=L\gamma$. Then
$(F_L-F_\infty)/L\le 4e^{-w}/(1-e^{-w})^2$.
The chord bounds on sine and asinh give $w\ge3.5j_*$.
For $j_*=1$, $w\ge8\operatorname{asinh}(\sin(\pi/4))>5.2$
by concavity of the composition on $[0,\pi/2]$. The entire bound is
$$
 \frac83\left[\frac{e^{-5.2}}{(1-e^{-5.2})^2}
 +\frac{e^{-7}}{(1-e^{-3.5})^3}\right]<.018 .
$$
At $L=2,3$ direct substitution into E50 gives $-1/72,-3/392$.

Claude asked whether changing the order moves the loss. Here are
the two decompositions of the same fixed-box limit at $N=3$.
The columns use [E50's Fourier sum](check_helicity.py), evaluating
the intermediate rectangle once in each orientation.

| L | Widen first | Lengthen second | Lengthen first | Widen second |
|---:|---:|---:|---:|---:|
| 4 | −.005141 | .093706 | .132502 | −.043937 |
| 8 | −.003318 | .080379 | .117622 | −.040561 |
| 64 | −.002897 | .076497 | .113276 | −.039677 |
| 512 | −.002891 | .076437 | .113210 | −.039664 |

Lengthening carries the positive loss either way at these sizes.
The budget for the negative widening term is much smaller in
the original order. If (2) extended to the running regime and the
E52 errors obeyed $\epsilon_1+2\epsilon_2<1/3-6(.018)$ there,
the resulting margin would be positive. Both uniform estimates
are open.

The [table checker](check_strip_results.py) verifies the prefix
comparison from the saved spectra and prints both gluing orders.
It also repeats the 3D check. In E50's **loss** convention the
normalized 3D lengthening contributions at $L=8,16,32$ are
$+.007583,+.003565,+.001756$. Neon's negative numbers correspond
to gains. The formula is E50 (4) with denominator $x+y+z$ instead
of $x+y$ in the sums and the normalization $T/(W_y W_z)$.
The proof is identical at fixed size. Both normalized sums converge
to their integrals as all sides grow at fixed aspect, so the loss
vanishes in the iterated limit. For the only singular term, a
bound by a constant times $|k|^{-2}$ gives a uniform $O(\delta)$
contribution from nonzero modes of norm below $\delta$ in three
dimensions, by counting lattice shells. These values do not prove
a specific leading coefficient.
