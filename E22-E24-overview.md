# After E21. Loop detectors and completeness

[Periodic criterion](E21-pairing.md) · [Source review](E21-reading.md)

| Note | Finding | Limit |
|---|---|---|
| [E22. Strip](E22-strip.md) | One perimeter sees $64/\pi^4$ of the leading pairing defect asymptotically. Any decoder using exact plaquette lengths plus fixed-noise local intervals sees only order $1/n$. | Free ladder, weak coupling first, then long time, then length |
| [E23. Cube](E23-cube.md) | Six smoothly weighted color scalar products retain the entire lowest singlet shell. Sharp plane sums lose a logarithmic factor in amplitude. | Fixed-size Gaussian limit on a free spatial cube. At fixed aspect the full thermal trace matters. |
| [E24. Tail](E24-detector-tail.md) | A residual affinity controls information missed by the detector. The thermal law costs at most twice the projection error of any reference. | General comparison. A mesh-independent tail budget is proved only in the Gaussian control. |

The next interacting experiment should measure how much resampling
at fixed smooth scores changes the law of the opposite slice. On a
spatial torus keep global holonomies as well. Neither the Gaussian
calculation nor the pilot below supplies a uniform interacting estimate.

## A finite magnetic pilot

[Run with Node.js](check_loop_witness.js). This is a numerical test
of the two-square SU(2) transfer. There is **no** cutoff error bound.
The two rows at electric and magnetic parameter 8 show substantial
cutoff drift. Treat them as evidence for how to design the next test.

In the trivalent basis of [the magnetic examples](magnetic.md), the
path representation dimensions are $a,i,j$ (shared, outer, outer).
Retain $i,j\le N$ and all permitted $a$. The electric eigenvalues
are $k_a k_i^3k_j^3$. Let $U_1,U_2,U_3$ be multiplication by the
fundamental traces of the two elementary loops and the perimeter
respectively. These are full traces. Exponentiate the compressed
$(U_1+U_2)\beta_s/4$ for the magnetic half-weight with a scalar shift.
Use the resulting symmetric transfer $T$.

For clarity, the matrix element used for $U_1$ sends
$(a,i,j)\to(b,k,j)$ with $b=a\pm1$, $k=i\pm1$. It is
$\sqrt{ib/(ka)}$ times $p$ for $k=i+1$ and times $1-p$ for $k=i-1$,
where
$$
 p=\frac1i\left[\frac{i+1}{2}+
 \frac{a^2+i^2-j^2-1}{2(a^2-1)}\frac{b^2-a^2-3}{4}\right].
$$
Use zero for the second term at $a=1$. This is spin-half recoupling.
In the total-$a$ subspace the spin on leg $i$ projects onto the
total spin with coefficient $(a^2+i^2-j^2-1)/(2(a^2-1))$ by the
Casimir identity. The two eigenvalues of twice its dot product with
the extra spin half are $(i-1)/2,-(i+1)/2$, giving the displayed
probability. Normalization of the two trivalent basis states gives
the square-root prefactor. Relabel the legs for the other loops.
The script checks symmetry and uses one extra representation shell
between two trace factors in the measured second moments.

For the pilot form $K=T^{s/2}$ and the positive joint density
$J(x,y)=K(x,y)^2/\operatorname{Tr}T^s$ on the orbit space. Under
the true pairing $p$ use two independent copies $(x,y),(z,v)$.
For weights $w$ score the pairing by
$$
 g=\sum_i w_i[U_i(x)-U_i(z)][U_i(y)-U_i(v)].
$$
The exchanged law $q$ negates its expectation. Cauchy–Schwarz on
$(\sqrt p-\sqrt q)(\sqrt p+\sqrt q)$ gives
$(E_p g)^2/(2 E_p g^2)\le\Delta_{\rm obs}$. All needed moments
come from $\operatorname{Tr}(K F K G)/\operatorname{Tr}T^s$.
The script divides this lower bound by
$D=1-\operatorname{Tr}(T^{2s})/(\operatorname{Tr}T^s)^2$.
If truncation makes the pointwise kernel signed, the actual
Hellinger defect is at most $D$ by the triangle inequality for the
four-kernel trace. Thus the ratio still gives a conservative witness
within the finite model, up to floating point error. It is a lower
bound from one test, not a decomposition into additive shares.

| $\beta_e,\beta_s$ | $s$ | $N$ | $D$ | Both elementary | Perimeter only | Best tested $(1,1,w_3)$ |
|---|---:|---:|---:|---:|---:|---:|
| 16, 0 | 14 | 5 | .018101 | .933 | .036 | .959 |
| 4, 4 | 2 | 6 | .007795 | .804 | .405 | .931 |
| 4, 4 | 2 | 8 | .007802 | .804 | .405 | .931 |
| 8, 8 | 4 | 6 | .00000675 | .420 | .555 | .754 |
| 8, 8 | 4 | 8 | .00001036 | .606 | .661 | .969 |

For the first two elementary loops use $(1,1,0)$ and for the perimeter
use $(0,0,1)$. The grid for the combined score is $-2\le w_3\le4$
in steps of .01. These are small controls outside the hypotheses of
the four-dimensional propagation criterion.
