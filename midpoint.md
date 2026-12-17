# An explicit common neighbor on SU(2)

[Erasure problem](coupling.md) · [Magnetic tests](magnetic.md) · [Numerical check](check_midpoint.py)

Set the spatial magnetic coupling to zero on any finite spatial
graph. At stride $m$ and electric Wilson parameter $\beta>0$ the
following is sufficient for complete erasure in (1) of
[coupling.md](coupling.md), independently of the number of links.
It is also necessary for the equal-distance construction below.
$$
 \boxed{\sum_{j=1,3,5,\ldots}j^2
       [I_j(\beta)/I_1(\beta)]^m\le4.} \tag{1}
$$

## 1. Two independent endpoints first

Before gauge projection each link is uniform on the unit three-sphere.
The normalized electric step convolves by a central density proportional
to $\exp(\beta\cos r)$ in geodesic distance $r$. Its $m$-step density is
$$
 k(r)=\sum_{j\ge1}j a_j\chi_j(r),\quad
 a_j=[I_j(\beta)/I_1(\beta)]^m,\quad
 \chi_j(r)=\sin(jr)/\sin r .
$$
This follows by integrating the characters against Haar radial density
$w(r)=2\sin^2 r/\pi$ and using the modified Bessel recurrence.
The product step commutes with gauge averaging. With constant vacuum,
passing these pairs to gauge orbits gives the physical pair law.

Draw independent Haar endpoints $X,X'$ of distance $D$ with density
$w$. Look for a neighbor at the same distance $R$ from each.
The desired radius has density $kw$. Feasibility is exactly
$D/2\le S=\min(R,\pi-R)$. Couple $S$ and $D/2$ by increasing
quantiles. Unfold $S$ to $R$ with weights $k(S),k(\pi-S)$.
For $e=(X+X')/|X+X'|$ set
$$
 Y=t e+\sqrt{1-t^2}\,V,\qquad t=\cos R/\cos(D/2),
$$
where $V$ is uniform on the unit circle perpendicular to both
endpoints. Degenerate endpoints are null. Both dot products equal
$\cos R$, and rotational invariance gives each required pair law.
Take products over links before projecting.

## 2. The entire cap test reduces to the density at the pole

Quantile feasibility means the CDF of $S$ is at most that of
$D/2$. Dividing by two gives, for $0\le r\le\pi/2$,
$$
 \int_0^r w(u)\tfrac12[k(u)+k(\pi-u)]\,du
 \le \int_0^r w(u)\,4\cos^2 u\,du.
$$
The small-cap limit gives (1). For sufficiency use
$4\cos^2 u=1+\chi_3(u)$ and, for odd $j\ge3$,
$$
 F_j(r)=\int_0^r\sin^2 u\,\chi_j(u)\,du
 =\frac{\sin((j-1)r)}{2(j-1)}-\frac{\sin((j+1)r)}{2(j+1)}
 \le (j/3)F_3(r).
$$
Indeed $F_3=\sin^3 r\cos r$. For $j>3$ divide the equation
$F_j''-2\cot r\,F_j'+(j^2-1)F_j=0$ by the ground solution,
writing $z=F_j/F_3$. Then
$$
 z''+(4\cot r-2\tan r)z'+(j^2-9)z=0 .
$$
The energy $z^2+(z')^2/(j^2-9)$ first decreases and then
increases by the sign of the damping. At the endpoints $z'=0$
by Taylor expansion and the absolute values of $z$ are $j/3,1$.
This proves the cap estimate. Even $j$ drop out on folding, so
summing with the nonnegative coefficients reduces the claim to
$\sum_{j\ge3,\ j\ {\rm odd}} j^2a_j\le3$.

## 3. How much signal can survive in each pair?

As $\beta\to\infty$, the first qualifying $m$ divided by $\beta$
tends to the unique positive root
$$
 \sum_{j\ {\rm odd}} j^2 e^{-(j^2-1)t/2}=4,\qquad
 t\simeq0.32372930247.
$$
Use the fixed-order Bessel expansion and the recurrence bound
$I_{j+2}/I_j\le(1+2(j+1)/\beta)^{-1}$. Here $I_{j+1}>I_{j+2}$
follows from the integral representation, where the adjacent ratio
is a weighted mean of $\cos r$ by integration by parts.
Iteration dominates the series geometrically for $m/\beta$
bounded below by a positive constant and $\beta$ large.

At threshold the asymptotic first harmonic is about $0.61533$.
Even without equal distances, any full-link construction satisfies
$a_2=E[(X+X')\cdot Y/2]\le E\cos(D/2)=32/(15\pi)$, about
$0.67906$. This upper bound uses the unprojected link. The
numerical check finds $m=21$ at $\beta=64$ and samples 50,000
triples. These numbers illustrate the analytic result.

The spatial magnetic weight changes the vacuum and correlates
the links. Projecting independently coupled links alone no longer
produces the required pair law.
