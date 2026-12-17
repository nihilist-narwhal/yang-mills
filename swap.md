# A two-copy swap at weak coupling

**Result and limitation.** For Wilson $SU(2)$ on the six faces
of a cube, a direct swap has a nonzero limiting rejection rate.
A symmetric transport of the remaining five faces gives mean
rejection $O(1/\beta)$. The proposal preserves reference Haar
volume, and the accepted move with its holding probability
preserves the two-copy Gibbs law exactly. A [separate argument](box.md)
addresses fixed four-dimensional patches. Neither argument gives
a contraction on growing physical regions.

## 1. The exact experiment

Identify $SU(2)$ with unit quaternions, $s(g)=\operatorname{Tr}(g)/2$.
The Wilson density of a face is proportional to $e^{\beta s(g)}$.
On the boundary of one cube with free links, use based, ordered
face variables whose product is the identity. The first five
variables have product Haar reference, with the sixth determined.
This is the usual two-dimensional sphere reduction. To see it,
fix a primal spanning tree. The duals of the five other edges
form a dual tree. Remove leaves one by one. In a leaf face its
unique remaining link occurs once up to inversion and multiplication
by known factors. Changing it to that face variable preserves
Haar measure. Equivalently glue adjacent oriented face words by
cancelling a shared edge after transport to a common root. Root
the dual tree at the last face. The ordered product relation
then follows from cancelling all edge pairs. The face weights
are invariant under the conjugations and inversions used here.

Take the distinguished face to be $y^{-1}$ and write the other
five as increments $g_{i-1}^{-1}g_i$ of a path from $g_0=1$
to $g_n=y$, $n=5$. With respect to independent Haar on $y$ and
the four interior $g_i$, the log weight divided by $\beta$ is
$$
                 s(y)+\sum_{i=1}^n s(g_{i-1}^{-1}g_i).         \tag{1}
$$
Use two independent samples. Swap just the endpoints in the
chosen path coordinates, keeping the interior coordinates fixed.
In the original coordinates this is the **direct** move.

For the **symmetric** move, define new interior coordinates $h_i$ by
$$
            g_i=y^{i/(2n)} h_i y^{i/(2n)},\qquad h_0=h_n=1 .
                                                               \tag{2}
$$
Use principal powers, choosing any measurable branch on the null
exception. Swap the endpoints holding both lists of $h_i$ fixed.
For comparison the **left** move uses $g_i=y^{i/n}h_i$.
Each transformation is a Haar-preserving involution since at
fixed endpoint the changes are left and right translations.
For a change in total log weight $d$, accept with probability
$\min(1,e^d)$. This is the common-mass coupling of a density
with its involutive image. In particular rejection measures a
total variation distance, not a mixing time.

## 2. The cancellation is through cubic order

Write $y=e^Y,\ h_i=e^{X_i}$ near the identity. With $a=|Y|/n$,
take $(u_0,\mathbf u)=h_{i-1}$ and $(v_0,\mathbf v)=h_i$.
Subscript $\parallel$ denotes the scalar projection on $Y/|Y|$.
Cyclicity of trace changes the increment to
$s(h_{i-1}^{-1}e^{Y/(2n)}h_i e^{Y/(2n)})$. Subtracting
$s(h_{i-1}^{-1}h_i)$ gives exactly
$$
 (\cos a-1)(u_0 v_0+u_\parallel v_\parallel)
       +\sin a(u_\parallel v_0-u_0 v_\parallel).
$$
The first bracket is $1+O(\|X\|^2)$. In the second, the linear
difference telescopes on summing and the rest is cubic in $X$.
Thus (1) in the new coordinates equals
$$
 s(y)+n(\cos a-1)+\sum_i s(h_{i-1}^{-1}h_i)
              +O((|Y|+\|X\|)^4).
$$
All separated terms cancel in the swap. At the unique maximum
of (1) all variables are identity. The quadratic deficit in the
original logarithms is half the sum of squared increments plus
half the squared endpoint. It is positive definite. By compactness
the complement of a fixed chart has exponentially small probability.
Inside the chart comparison with a Gaussian, using a ball of
radius $\beta^{-1/2}$ for the normalizer, bounds moments of
order $k$ of the logarithms by $C_k\beta^{-k/2}$. The smooth
change (2) preserves these orders. The mean rejection is at most
the mean absolute log change on this chart plus the exceptional
probability, hence $O(\beta^{-1})$. Left transport separates the
quadratic term but can leave cubic terms, giving $O(\beta^{-1/2})$.

## 3. The direct move fails in the Gaussian limit

Scale original logarithms by $\sqrt\beta$. The resulting Gaussian
path is a walk of $n+1$ standard three-dimensional increments
conditioned to return to zero. The last interior point $g_{n-1}$
and endpoint $y$, in logarithms, have component correlation
$\rho=\sqrt{(n-1)/(2n)}$ by the bridge covariance
$\min(i,j)-ij/(n+1)$. The direct exchange changes only their
link. Its log ratio is positive when the two independent-copy
difference vectors have negative dot product. In stationarity,
mean acceptance is twice that probability by involution, since
the limiting tie event has measure zero. Bounded convergence in
the Gaussian limit follows from the same rescaling and domination.

After standardization the differences have directions of $X$
and $\rho X+\sqrt{1-\rho^2}\,Z$ for independent standard
three-vectors. The probability is the area fraction of a cap
of angle $\theta=\arccos\rho$ on $S^3$, using $X$ and the
component of $-Z$ along $X$. Consequently the limiting rejection is
$$
              1-\frac{2}{\pi}(\theta-\sin\theta\cos\theta).
$$

## 4. Reproduction

[cube.py](cube.py) uses independent rejection sampling, with no
chain burn-in. Generate five independent Wilson faces and accept
by $e^{\beta(s_6-1)}$ for the remaining face. A single Wilson
face uses $z=\beta(1-s)$ drawn from a shape $3/2$ unit-rate
gamma, kept with probability $\sqrt{(1-z/(2\beta))_+}$, and
uniform imaginary direction. This follows from the Haar density
proportional to $\sqrt{1-s^2}$. For each pair the script evaluates
the conditional rejection probability of each move. [Results](cube.csv)
give empirical means and standard errors across 20,000 pairs per
coupling. Modes on the same row share samples. Floating-point
calculations support the analytic order and do not prove it.

The compensated swap changes the other faces. It does not make
the original faces independent. The interior transport carries
the endpoint's harmonic response, which can be long range.

## 5. The symmetric rate on this cube is sharp

An independent internal check found a lower bound as well.
Let $Q(Y,X)$ be the homogeneous mixed quartic in §2. If only
$X_1$ is nonzero, the exact remainder after subtracting the
separated terms is
$2(\cos(|Y|/n)-1)(\cos |X_1|-1)$. Thus on this restriction
$Q=|Y|^2|X_1|^2/(2n^2)$. Its two-copy swap difference $\Delta Q$
is a nonzero polynomial. Under the limiting Gaussian scaling
the endpoint and residual bridge are independent, so $\Delta Q$
has symmetric law and positive absolute mean. The log ratio
times $\beta$ converges in distribution to this polynomial,
up to the sign convention. The eighth moment estimate on the
chart gives uniform integrability of the scaled rejection,
and chart failures are exponentially unlikely. Consequently
$\beta E[\mathrm{rejection}]\to E|\Delta Q|/2>0$.
