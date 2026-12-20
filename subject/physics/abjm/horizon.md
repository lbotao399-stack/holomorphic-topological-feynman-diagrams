# The magnetic horizon and its shifted RR lattice

**[P+C]** In the [probe Page dictionary](page.md) with
ranks $N_1,N_2$ and levels $(k+h,-k)$, the [minimal uplift](uplift.md)
of the universal hyperbolic black hole has the following
test. Assume that the fibre periods give a [smooth massive
solution](periods.md). For genus $g>1$, a flat horizontal
$B$ period making the full horizon Page class belong to
$\sqrt{\widehat A}\,\mathrm{ch}\,K^0$ exists exactly when

$$
 \boxed{\quad
 g\text{ is odd}\quad\text{or}\quad
 (N_1,k+h)\in(2\mathbb Z)^2\quad\text{or}\quad
 (N_2,k)\in(2\mathbb Z)^2 .\quad}
$$

This is a statement about this flux lattice. The local metric
itself exists for either parity. The [node calculation](twist.md)
specifies the sector of the gauge twist tested by the same rule.

## Local solution

Use [Azzurli et al. (3.1)–(3.3)](https://arxiv.org/abs/1707.04257).
Their Maxwell field is $2f$ in the [uplift convention](uplift.md).
For the unit negative-curvature metric on $\Sigma_g$ and its
volume form $\mathrm{vol}_{\Sigma_g}$,

$$
\begin{aligned}
 ds_4^2&=-V\,dt^2+\frac{d\rho^2}{V}+\rho^2 ds^2_{\Sigma_g},&
 V&=\left(\rho-\frac1{2\rho}\right)^2,&
 f&=\tfrac12\mathrm{vol}_{\Sigma_g}.
\end{aligned}
$$

In coordinates with $ds^2_{\Sigma_g}=(dx^2+dy^2)/y^2$,
$\sqrt{-g_4}\,f^{xy}=1/(2\rho^2)$. The mixed Ricci tensor
in order $t,\rho,x,y$ has diagonal entries

$$
\begin{aligned}
 -V''/2-V'/\rho&=-3-\frac1{4\rho^4}
     &&\text{twice},\\
 (-1-V-\rho V')/\rho^2&=-3+\frac1{4\rho^4}
     &&\text{twice}.
\end{aligned}
$$

Thus the [ten-dimensional equations](uplift.md) hold.
The double horizon at $\rho=1/\sqrt2$ has $V''=8$.
Its near-horizon squared radii before the common warp are
$1/4$ and $1/2$. The internal fibration is a triangular
change of coframe of determinant one. The ten-dimensional
area therefore uses precisely the internal integral of the
[Einstein coefficient](free_energy.md). Gauss–Bonnet gives

$$
 m=\frac1{2\pi}\int_{\Sigma_g} f=g-1,\qquad
 S_{\rm BH}=\frac{4\pi(g-1)}{8G_4}=(g-1)F_{\rm grav}.
$$

Here $F_{\rm grav}$ uses the actual Page data. Inserting the
[period relation](periods.md) gives, with $s=x_+^4$,

$$
 S_{\rm BH}=(g-1)\frac{\sqrt3\pi}{10}
 \frac{(n_2^2-2n_0 n_4)^{5/2}}{|n_0|^3}
 \frac{s^{3/2}(5-s)}{(1-s)^{5/2}} .
$$

The metric and entropy use the classical action. The shifted
probe dictionary below is extra charge information.

## The eight-manifold

Let $u$ integrate to one on $\Sigma_g$ and let
$c_1(\mathcal L)=m u$. The fibre coordinate $a/2$ has
period $2\pi$. Its connection gains $A$, where $dA=f$.
In the two homogeneous doublets of $\mathbb{CP}^3$ its
circle rotates the relative phase. With the north doublet
untwisted the horizon is the bundle of lines

$$
 M_8=\mathbb P\big(\mathbf1^{\oplus2}\oplus
                  (\mathcal L^{-1})^{\oplus2}\big)
          \longrightarrow\Sigma_g .
$$

For $H=c_1(\mathcal O(1))$ the sign can be checked directly.
Return to the internal radial coordinate $y$.
The reflection-invariant extension of the hyperplane class
has representative

$$
 X=\frac{(1+y)J_1+(1-y)J_2+2\widehat Z-2y f}{8\pi},
 \qquad
 \widehat Z=-\tfrac12 dy\wedge(\xi+2A).
$$

It is closed since $d(\xi+2A)=J_2-J_1+2f$. At the two
fixed spheres the restrictions are respectively
$J_1/(4\pi)-m u/2$ and $J_2/(4\pi)+m u/2$.
Hence $H=X+m u/2$ restricts to the fibre hyperplane at
the north and to the hyperplane plus $m u$ at the south.
In even cohomology the projective bundle formula gives

$$
 u^2=0,\qquad H^2(H-mu)^2=0,\qquad X^4=0 .
$$

The relative Euler sequence gives two copies each of
$H,H-mu$ as stable complex tangent roots in the fibre.
The surface contributes even $c_1$ and zero $p_1$.
In particular $M_8$ is spin, and

$$
 p_1=2H^2+2(H-mu)^2=4X^2,\qquad
 \sqrt{\widehat A}=1-X^2/12 .
$$

The degree-eight term vanishes because the fourth powers
combine into a multiple of $X^4$. The two normal directions
in the static exterior are trivial.

## Why the Page extension is symmetric

In the gauge $B_0=F_2/F_0$ the full potential for the NS
field is $\widehat B_0-\operatorname{Re}(U\mathcal F)$
from [the uplift](uplift.md). It is globally defined.
On the horizon $*_4 f$ pulls back to zero. Each Page degree
therefore restricts to the covariantized background plus
$f\wedge\operatorname{Re}\widehat\Omega$ in the corresponding
units. Terms with $f^2$ pull back to zero.

Reverse the orientation of the base and interchange the
doublets, sending $y\mapsto-y$ and $\xi+2A\mapsto-(\xi+2A)$.
One may use an area-reversing diffeomorphism of the surface
and the induced identification of the pulled-back line with
its inverse. The class is independent of the chosen connection.
Indeed changing $A$ by a closed one-form $\gamma$ changes a
covariantized Page background $\eta$ by
$\gamma\wedge\iota_k\eta=-\gamma\wedge d\operatorname{Re}\Omega$,
an exact form on the bundle after covariantizing, since a
third base leg vanishes. The background strengths are even
under the doublet interchange. $R$ and $U$ in (2) of the
uplift are odd, compensating $f\mapsto-f$. Thus the Page
class is invariant. So is $X$, whereas $u$ changes sign.

In degree $2j$ the possible extra class $u X^{j-1}$ is odd.
This also rules out a degree-eight component, since $X^4=0$.
As a sign check, on the north sphere
$\operatorname{Re}(i x_1)=-(1-s)/p$ in the uplift.
The Page four-form on the surface times that sphere has
period $-8\pi^2 m l^3(1-s)/(p\alpha)=-m n_4^b$, exactly
the restriction of $n_4^b X^2$ in [the original gauge](geometry.md).

Extend the internal closed $B$ shift along $X$ and let
$\eta u$ be the remaining flat shift in string units,
$\eta\in\mathbb R/\mathbb Z$. The resulting Page class is

$$
 e^{-\eta u}(n_0+n_2 X+n_4 X^2+n_6 X^3).
\tag{1}
$$

## Integral test

Set $d=N_2-N_1$. Use the [shifted periods](page.md)
$(n_0,n_2,n_4,n_6)=(h,k,d-k/2-h/12,N_1+k/12)$.
Divide (1) by $\sqrt{\widehat A}$. The resulting polynomial is

$$
 (1-\eta u)\left[h+k X+(d-k/2)X^2+(N_1+k/6)X^3\right] .
$$

The integral $K^0$ basis over $K^0(\Sigma_g)$ is supplied by
the first four powers starting at zero of $\mathcal O(1)-1$.
Their characters are the powers of $T=e^H-1$. On the surface
the character lattice has basis $1,u$. Before the horizontal
shift the four coefficients in powers of $e^X-1$ form the column

$$
 c=(h,k,d-k,2N_1-N_2+k)^{\mathsf T}.
$$

Replacing $e^X-1$ by $T-mu(1+T)/2$, the coefficients become
$c-u b$ with

$$
 b=\eta c+\frac m2
 \begin{pmatrix}
 0&1&0&0\\0&1&2&0\\0&0&2&3\\0&0&0&3
 \end{pmatrix}c .
$$

The following change of basis has determinant of absolute
value one,

$$
 \begin{pmatrix}
 1&1&0&0\\0&1&0&0\\0&0&1&1\\0&1&2&1
 \end{pmatrix} b
 =
 \begin{pmatrix}
 (k+h)\eta\\ k(\eta+m/2)\\ N_1\eta\\ N_2(\eta+m/2)
 \end{pmatrix}
 +m\begin{pmatrix}
 d\\ d-k\\5N_1-2N_2+2k\\6N_1-2N_2+2k
 \end{pmatrix}.
$$

Consequently integrality requires precisely

$$
 \boxed{\quad (k+h)\eta,\quad N_1\eta,\quad
             k(\eta+m/2),\quad N_2(\eta+m/2)\in\mathbb Z .\quad}
\tag{2}
$$

For even $m$ take $\eta=0$. For odd $m$ one can use $0$ if
the second node has even rank and level, or $1/2$ if the first
does. Otherwise both $\gcd(N_1,k+h)$ and $\gcd(N_2,k)$ are
odd. By Bézout both $\eta$ and $\eta+m/2$ would have odd
denominator, which is impossible. When solutions exist
they form a coset of the subgroup of order
$\gcd(N_1,N_2,k,h)$ in $\mathbb R/\mathbb Z$.

The [node duality](page.md) gives a separate check.
The integral change $B\mapsto B-H$ sends

$$
 (N_1,N_2,k,\eta)\mapsto
 (N_2,2N_2-N_1+k+h,k+h,\eta-m/2).
$$

In the order (2), let $v$ be the column of the four tests.
The new column is

$$
 v'=\begin{pmatrix}
 2&-1&0&0\\1&0&0&0\\0&0&0&1\\1&0&-1&2
 \end{pmatrix}v-m\begin{pmatrix}h\\0\\N_2\\N_2\end{pmatrix}.
$$

The matrix has determinant one. The allowed horizontal
periods are carried bijectively between frames.

Run `python subject/physics/abjm/horizon.py` with SymPy.
[Replay](horizon.py) · [Results](horizon.log) · [Gauge sectors](twist.md)
