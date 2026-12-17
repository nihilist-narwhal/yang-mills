# What the two cuts detect

These are controls for the [Wilson bridge argument](bridge.md).
The useful comparison is between the loss $N$ at the near cut
and the recovery $A$ at the far cut. Both are squared differences
of conditional predictions. The retained fraction
$q_{\rm raw}=1-N/(H-\|\text{pin prediction}\|^2)$ measures the
actual near contraction on one word. A small $A/N$ cannot by
itself imply a gap.

## One spatial square with a periodic time direction

Use four spatial links in a square and one magnetic plaquette,
with no other spatial links. The orbit is a single conjugacy
class with half trace $\cos\theta$. Haar has density
$2\sin^2\theta/\pi$ on $[0,\pi]$. Write $K$ for class convolution
by $\exp(\beta\cos\theta)$, up to scalar normalization. Its
character multipliers after normalization are
$I_{j+1}(\beta)/I_1(\beta)$. Integrating four independent link
increments against a function of the loop gives $K^4$, by
centrality. The transfer is
$$
 T=M K^4 M,\qquad M(\theta)=\exp(\beta_s\cos\theta/2).
$$
With no spatial potential the gap per step is exactly
$-4\log(I_2/I_1)$. This provides a separate numerical check.

For a time circle of length $2L$, place the trace $S$ at time
zero, with cuts $x$ steps later and $y=L-x$ steps earlier. The
predictor is the entrywise quotient
$$
 \frac{(T^x S T^y)(i,j)}{T^{x+y}(i,j)}.
$$
The pair weight is proportional to $T^{x+y}(i,j)T^{2L-x-y}(j,i)$.
For first and second differences combine the numerators with
coefficients $(1,-1)$ and $(1,-2,1)$, moving each insertion back
one step at a time. The computation uses three-cut laws for
squared differences and checks against subtraction of norms.
The test uses $x=b=1$ in lattice steps. The numbers below use
$L=12$.

| Electric $\beta$ | Magnetic $\beta_s$ | $q_{\rm raw}$ | $A/N$ raw | First difference | Second difference |
|---:|---:|---:|---:|---:|---:|
| 32 | 0 | .676469 | .009783 | .086244 | .037641 |
| 128 | 0 | .823976 | .029412 | .655003 | .400987 |
| 512 | 0 | .842188 | .032518 | .904069 | .835456 |
| 2048 | 0 | .845337 | .032976 | .975041 | .963739 |
| 2048 | $4/\beta$ | .845337 | .032976 | .975024 | .963705 |

The second difference that helps a single Gaussian mode below
still allows over 96% recovery on this compact example. The raw
word avoids this particular loss. Equation (10) of the
[argument](bridge.md) explains how to use it. The magnetic pilot
is anisotropic, chosen to have potential of order $1/\beta$ per
electric diffusion step. This is **not** a four-dimensional
continuum scaling test.

### How a short time circle fakes strong contraction

Keep $\beta=2048$, $\beta_s=0$ and vary only the period.

| Half period $L$ | Raw $A/N$ | Raw retained fraction |
|---:|---:|---:|
| 12 | .03297642 | .84533739 |
| 96 | .00042208 | .97794258 |
| 768 | .00000171 | .99398490 |
| 6144 | < .00000001 | .99415634 |

At long period the squared eigenvalue $(I_2/I_1)^8$ gives the
last column's limit by stationary transfer. The far recovery
vanishes while the apparent near loss drops from 15.47% to
0.584%. This is why the near estimate must survive large volume.
A fixed-period improvement in a conditional prediction can be
caused by the pin itself. None of these finitely many ratios
disproves or establishes the limiting comparison (9).

[Code](check_plaquette.py) uses Gauss–Chebyshev quadrature of
the second kind. Integration of the relative axis yields the
kernel proportional to
$\exp(\beta\cos\theta\cos\phi)\sinh(v)/v$ with
$v=\beta\sin\theta\sin\phi$. The sines cancel against square
roots of the quadrature weights. The two resolutions 192 and
240 agree within $10^{-8}$ absolute on the reported measures.
These are floating-point checks, without certified enclosures.

## A free Gaussian mode can distinguish the two estimates

Let $h=a\omega>0$ and $r=e^{-h}$. For the stationary Gaussian
chain with correlation $r$ per step, choose variance
$\sigma^2=r/(\beta(1-r^2))$ so the mixed density term is
$\beta xy$. The optimal two-site Poincaré constant is
$C=\sigma^2(1+r)$ by diagonalization. Thus
$\beta C=1/(e^h-1)$, and the lower bound $J(\beta C)/(2a)$ is
asymptotic to $\pi\omega/4$ as $h\downarrow0$. The sharper
direct test on $Z_s$ is exact. Its variance is
$$
 \sigma^2[(1-s)^2+s^2+2rs(1-s)]+s(1-s)/\beta .
$$
The linear prediction attains Gaussian Poincaré at each time.
Its endpoint variance ratio is $r^2$, giving integrated rate
$2h$. For arbitrarily soft modes the required physical bound on
$a\beta C$ fails. For a fixed positive lower frequency it holds.

On a circle of $2L$ steps the normalized covariance is
$c(j)=\cosh((L-|j|)h)/\cosh(Lh)$ for $|j|\le 2L$.
For the raw field at zero the squared prediction on cuts $x,-y$
in units of the on-site variance is
$$
 H(x,y)=\frac{(c(x)+c(y))^2}{2(1+c(x+y))}
       +\frac{(c(x)-c(y))^2}{2(1-c(x+y))}.
$$
Apply the time difference with stride $\delta$ to each of the
two numerator inputs before squaring, replacing $(x,y)$ by
$(x+\delta,y-\delta)$ for the shifted input. Substitution into
(8) and hyperbolic addition give the following $A/N$ ratios at
$y=L-x$, with both cuts outside the word.

| Input | $A/N$ |
|---|---|
| Field | $[\sinh((x+b)h)/\sinh(yh)]^2$ |
| First difference | $[\cosh((x+b+\delta/2)h)/\cosh((y-\delta/2)h)]^2$ |
| Second difference | $[\sinh((x+b+\delta)h)/\sinh((y-\delta)h)]^2$ |

At $L=40,x=4,b=3,\delta=2,h=10^{-4}$ these give .0378085,
.9999884 and .0700690 respectively. In particular for $x+b<y$
the raw ratio is at most $((x+b)/y)^2$ **uniformly in frequency**.
This property can hold in a massless system. The static near
estimate has to do real work.

## Full three-loop signal through the auxiliary bridge

In the electric [three-loop example](cut.md), endpoints on
each link are stationary Haar with kernel $k$. Given $Z_s=z$,
the last endpoint on that link has density proportional to
$\exp(v\widehat z\cdot y)$ on the unit three-sphere, where
$v=\beta |z|/(1-s)$. A degree $j$ spherical harmonic is multiplied
by $q_j(v)=I_{j+1}(v)/I_1(v)$ and evaluated on $\widehat z$
by the zonal convolution formula. With $r=|z|$, $w=\beta r/s$,
radial density is proportional to
$$
 r^3 e^{-\beta r^2/(2s(1-s))}
 \frac{I_1(w)}{w}\frac{I_1(v)}{v}.
$$
Write $D_j=E q_j^2$. By (2) and the spherical eigenvalue,
$$
 D'_j=\beta^{-1} E\left[
    (\beta q'_j(v)/(1-s))^2+j(j+2)q_j^2/r^2\right].
$$
Different link harmonics stay orthogonal by rotational symmetry.
For the unit-normalized test from the three-loop calculation,
the prediction variance is $V=D_1^{10}(1+3D_2)/4$. This retains
both representations on the shared edge. At $\beta=128$ the
full endpoint prediction has variance .754291335 and integrated
loss .245708665. [The check](check_bridge.py) integrates the
gradient separately from the known endpoint formula at four
couplings. It also checks the Gaussian and periodic identities.
This tests (2) on the full prediction. It gives no estimate for
the optimal constant of the interacting infinite-volume problem.
