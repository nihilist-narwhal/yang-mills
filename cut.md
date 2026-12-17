# Which information must cross a gauge cut?

**Finite calculation.** On a small open spatial lattice, all the
individual and pair readings of a natural loop basis still fail
to compose time steps. In this example exactly one binary label
repairs the cut. This calculation concerns the Wilson transfer
operator. There is no infinite-volume estimate here.

## 1. The cut calculation from Ising

[Huang §16.1, printed p. 103](https://hexagonmath.org/pdf/2612.02399v1#page=106)
contracts two copies with the **same** two intermediate states
before antisymmetrizing. For a self-adjoint positive transfer $T$
on a finite-volume physical Hilbert space, assume compactness and a unit simple top
eigenvalue. Then $\|\bigwedge^2 T\|=\lambda_2(T)$. This is just the
singular-value product rule. Across $m$ exact steps it gives
$\|\bigwedge^2 T^m\|=\lambda_2(T)^m$. One needs a strict contraction
at a **fixed physical thickness** independent of the regulators
to get a useful uniform bound. Multiple phases can defeat this
finite-volume strategy. See [the continuum alternative](visibility.md).

Let $P$ denote conditional expectation onto the retained readings
with respect to the slice reference measure, $Q=1-P$. In the same
Hilbert space, for any self-adjoint $T$,
$$
       PT^2P-(PTP)^2=(QTP)^*QTP.                            \tag{1}
$$
So even the two-step diagonal tests miss a positive term if
the readings do not close. This is the boundary analogue of
[the checkerboard test](https://github.com/nihilist-narwhal/ising-conformal-invariance/blob/906033924b6936d5e676f4538d176eba37c28051/ising-conformal-invariance/cloud/20261215/panorama/routing/separator.md).
A small norm on the compression alone cannot certify a gap.

## 2. A non-Abelian test on the cubic lattice

Use the three square faces based at the origin spanned respectively
by $(+e_1,+e_2),(+e_1,-e_2),(-e_1,+e_3)$. Include only their edges
and faces. The first two loops go out along the same edge and
return along disjoint length-three paths. The third shares only
the base point. The slice has eleven links and cycle rank three.
Call the based holonomies $A,B,C$ with that orientation. With
product Haar link measure, they are independent Haar variables.
The physical space is the simultaneous-conjugation invariant
part of $L^2(SU(2)^3)$, by fixing a spanning tree.

Write $s(U)=\operatorname{Tr}(U)/2$ and identify $SU(2)$ with unit
quaternions $(u_0,\mathbf u)$, with $s(U)=u_0$ in the usual
quaternion multiplication convention. Use all three $s(U_i)$
and all three $s(U_iU_j^{-1})$. Equivalently these give the
scalar parts and the entire Gram matrix of the imaginary vectors.
They include the information in $s(U_i U_j)$ as well.

Conjugation acts by $SO(3)$. When the three vectors span, their
Gram data identify two orbits, interchanged by simultaneously
inverting all three quaternions. Both have the same Haar weight.
In lower rank, an improper map can be repaired on the orthogonal
complement. Thus $P$ on invariant functions averages the identity
and simultaneous inversion. The missing bit is the sign of
$$
                  \tau=\det(\mathbf a,\mathbf b,\mathbf c).
$$
One extra trace $s(ACB^{-1})$ recovers it by the quaternion product.
More generally on a finite connected $SU(2)$ graph, after rooting a
tree, all vector dot products plus the orientation of the first
independent triple suffice. A labelled Gram factorization fixes all
vectors up to one orthogonal map. This concerns a common based
cycle basis. The extra measurement can be very long, and there
is no assertion that one **local** bit works for a large slice.

## 3. An exact loss for the Wilson operator

Use temporal gauge with normalized convolution on every spatial
link by $w_\beta(U)\propto\exp(\beta s(U))$, $\beta>0$. The
operator $K$ is the product convolution restricted to invariant
functions. The gauge projection acts trivially on those functions.
One symmetric step, up to an overall constant, is $T=MKM$, with
$M=\exp[\beta_s(s(A)+s(B)+s(C))/2]$. The two couplings may agree.
The real character multiplier for highest weight $n$ is
$$
 r_n=\frac{1}{n+1}\int\chi_n w_\beta\,dU
     =\frac{I_{n+1}(\beta)}{I_1(\beta)} .
$$
The last equality follows by integrating
$\sin((n+1)\theta)/\sin\theta$ against the Haar class density
$2\sin^2\theta/\pi$ and using the Bessel recurrence.

Take $f=s(A)s(BC^{-1})$, so $Pf=f$. Each of the ten unshared
links occurs once in the fundamental representation. Its convolution
contributes $r_1$ even for an inverse. On the shared link
the tensor square splits into singlet and spin one. The singlet
projection is Haar averaging the common left multiplication,
$$
 \int s(XA)s(XBC^{-1})\,dX=\tfrac14 s(ACB^{-1}).
$$
This last identity is isotropy of unit quaternions in four
dimensions. Thus
$$
 Kf=r_1^{10}\left[r_2 f+\frac{1-r_2}{4}s(ACB^{-1})\right],
 \qquad QKf=-\frac{r_1^{10}(1-r_2)}4\,\tau .                 \tag{2}
$$
Here the quaternion product uses $+\mathbf a\times\mathbf b$.
Under Haar, $E\tau^2=3!/4^3=3/32$ and $\|f\|^2=1/16$. The
relative squared loss $\|QKf\|^2/\|f\|^2$ is therefore
$$
                     \frac3{32}r_1^{20}(1-r_2)^2 .           \tag{3}
$$
It is positive at every finite $\beta>0$. For the full Wilson
step, $M$ and $P$ commute. Use the retained test $M^{-1}f$.
Then $QTM^{-1}f=M QKf\ne0$ exactly, including at isotropic
coupling. The numerical value (3) is for the kinetic part only.
The additional orientation reading makes the residual zero
because the enlarged algebra is the full physical slice algebra.

## 4. Why a small one-step error is misleading

For the electric control $\beta_s=0$, replace $r_j$ in (2)–(3)
by $r_j^m$ for $m$ steps, since the singlet and spin-one channels
are spectral subspaces on the shared link. At fixed $n$,
$r_n=1-n(n+2)/(2\beta)+O(\beta^{-2})$. The one-step relative
loss vanishes, yet at $m/\beta\to u>0$ it tends to
$$
              \frac3{32} e^{-30u}(1-e^{-4u})^2 .             \tag{4}
$$
This time scaling is an electric diffusion control on a fixed
graph. It has no identified four-dimensional Yang–Mills lattice
spacing. The [checks](check_cut.py) exercise the singlet projection,
the orientation sign and both time scales.

## 5. A relative failure even at arbitrarily late times

For the electric control the constant function is the ground state
and $f$ has mean zero. Put $z=r_2^m$. The singlet part of $f$
is $s(ACB^{-1})/4$, of squared norm $1/64$ by Haar invariance.
The orthogonal spin-one part therefore has squared norm $3/64$.
After $m$ steps the full squared signal is
$r_1^{20m}(1+3z^2)/64$. Dividing the lost norm from §3 by this
quantity gives
$$
 \frac{\|QK^m f\|^2}{\|K^m f\|^2}
       =\frac38\,\frac{(1-z)^2}{1+3z^2}
            \longrightarrow \frac38
           \qquad(m\to\infty,\ 0<\beta<\infty).
$$
Equivalently this is the fraction of the reflected two-end
correlation at separation $2m$ missed by conditioning only on
the six trace readings at the middle. The absolute lost norm
goes to zero. This example has three loops and no spatial
Wilson potential. It makes no assertion about the fraction in
the isotropic or infinite-volume problem.
