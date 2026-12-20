# Static wrapped particles in the massive $\mathbb{CP}^3$ solution

**[P+C]** In the magnetic particle equations of [Aharony,
Jafferis, Tomasiello and Zaffaroni (AJTZ), Appendix B](https://arxiv.org/abs/1007.2451),
on the [smooth symmetric branch](periods.md) with $0<x_+^4<1$,

* no smooth static D4 or D6 with closed abelian world-volume
  curvature satisfies both supersymmetry projections,
* a static D2 must be at a pole. Without string endpoints it
  then requires $n_0\mid n_2$,
* a D0 has nonzero string tadpole $n_0$.

Use the classical probe action, a connected smooth compact
internal cycle without boundary, no electric field and the
particle projection (B.12). The D4 argument is local off the
poles. No invariance of the embedding or magnetic field is
assumed. The spinor phases below are fixed by **(A.8)** and
checked against both rotated supersymmetries.

## 1. Fixing the crossed spinors

In the unit spinor basis $(\eta_+,\chi_+)$ of (B.25)–(B.27),
the two columns of coefficients are

$$
\begin{aligned}
 \eta^{11}_+&= i e^{A/2+i\theta+i\pi/4}
       \big(\cos\psi\,\eta_++i\sin\psi\,\chi_+\big),\\
 \eta^{21}_+&= e^{A/2+i\pi/4}
       \big(\cos\psi\,\eta_+-i\sin\psi\,\chi_+\big).
\end{aligned}
$$

This fixes a relative phase issue. Substitution of (B.28) as
printed into (B.27) gives coefficient zero on
$\operatorname{Re}\omega$ in the even two-form, since the
two coefficient pairs after removing their common phases are
$(\cos\psi,-\sin\psi)$ and $(\cos\psi,\sin\psi)$.
In (A.8) that coefficient is
$i e^{A+i\theta}\sin(2\psi)/8$. An overall phase cannot
restore it.

With the columns above the even form after removing
$i e^{A+i\theta}/8$ is

$$
 \left[\cos(2\psi)(1-j^2/2)-ij+
          \sin(2\psi)\operatorname{Re}\omega\right]e^{-i Z},
 \qquad Z=\frac{i}{2}z\wedge\bar z .
$$

Here $j,\omega,z$ are the structure forms in (A.10),
$Z$ is the unit area form of the radial and circle directions,
and products of forms are exterior products.
The odd coefficients in front of
$(1,j,\operatorname{Re}\omega,\operatorname{Im}\omega,j^2)\wedge z$
after removing $e^{A+i\theta}/8$ are

$$
 \left(-i\sin(2\psi),\,0,\,i\cos(2\psi),\,-1,\,
 i\sin(2\psi)/2\right).
$$

These are exactly the two expansions of (A.8), using
$j^2=(\operatorname{Re}\omega)^2=(\operatorname{Im}\omega)^2$
and zero mixed products on the four horizontal directions.
Apply (B.30) to both columns to obtain
$\eta^{12}_+,\eta^{22}_+$. This replaces $o$ by $-o$ in
(A.11) in both pure spinors. The [Clifford calculation](static.py)
checks the two expansions and every even component of the
crossed pairs.

For the particle one needs the crossed forms $\Psi_+$ and
$\widetilde\Psi_+$ in (B.13), (B.24). The horizontal two-form
in the first column of (A.11) before the rotation is

$$
 X=\cos(2t)j-\sin(2t)\operatorname{Re}\omega
   =\frac{-e^{2B_1}J_1+e^{2B_2}J_2}{4}.
$$

Write the complex scalar $a=\sin(2t)\sin(2\psi)+i\cos(2t)$,
the coefficient obtained by pairing the first column with
the rotated second one. Equation (B.27) gives

$$
\begin{aligned}
 \frac{8 e^{-A-i\theta}}{i}\,\frac{\Psi_+-\widetilde\Psi_+}{2}
 &=\left[a(1-X^2/2)+\cos(2\psi)X\right]e^{-i Z}\\
 &=\frac{a-i\cos(2\psi)}2\,e^{iX-iZ}
   +\frac{a+i\cos(2\psi)}2\,e^{-iX-iZ},\\
 \frac{8 e^{-A-i\theta}}{i}\,\frac{\Psi_++\widetilde\Psi_+}{2}
 &=\left[\cos(2t)\sin(2\psi)-i\sin(2t)\right]
              \operatorname{Im}\omega\,e^{-iZ}.
\end{aligned}
$$

The moduli of the two coefficients in the first equation are
$(1-\cos(2t)\cos(2\psi))/2$ and
$(1+\cos(2t)\cos(2\psi))/2$. Both are strictly positive off
the poles and add to one.

There is also a check on the phase ansatz. For the two columns
of each ten-dimensional spinor, after the common norm is
removed, the same Hermitian Gram matrix occurs,

$$
 \begin{pmatrix}
  1 & -i\cos(2t)\cos(2\psi)\\
  i\cos(2t)\cos(2\psi)&1
 \end{pmatrix}.
$$

Call this matrix $M$. If $U$ is the internal mixing matrix in
the equation preceding (B.12), unitarity of $\gamma_\parallel$
gives $U^\dagger M U=M$. The spacetime reality condition gives
$U\overline U=-1$, also for the inverse transpose used there.
Hence $MU=-U^T M$. Adding its transpose in the form
$M^T U=-U^T M^T$ gives $U=-U^T$ since $M+M^T=2I$.
The two-dimensional antisymmetric matrix has a single phase,
as in (B.12). This argument requires the invertible mixing
ansatz of Appendix B.

## 2. Two calibrations fix the tangent space

Let $G=\mathcal F-B$ be the magnetic two-form on the brane.
Equations (B.19), (B.22) require the real part of the
difference above, multiplied by $-i e^{i(\theta-\lambda)}e^G$
in the displayed normalization, to give the full
Dirac–Born–Infeld volume. Here $\lambda$ is the common
four-dimensional particle phase in (B.12). It cannot depend
on internal position.

For either of the orthogonal complex structures with forms
$Z\pm X$, let $K$ denote its compression to the tangent plane,
using an orthonormal tangent frame. Also use $G$ for the skew
matrix of the flux in this frame. The top coefficient of
$e^{G-iK}$ has modulus $|\operatorname{Pf}(G-iK)|$.
The Gram matrices of $G-iK$ and $G+iK$ have equal determinants
and average $-G^2-K^2$. Consequently

$$
 |\det(G-iK)|^2
 \le \det(-G^2-K^2)
 \le \det(1-G^2)=\det(1+G)^2 .
$$

The first inequality is the geometric-mean bound for two
positive matrices. Conjugate by the inverse square root of one
and apply $(1+s)/2\ge\sqrt{s}$ to the relative eigenvalues.
A singular Gram matrix cannot give equality with the positive
last term. The second inequality uses $-K^2\le1$.
Equality throughout requires the two Gram matrices to coincide,
so $[G,K]=0$, and $-K^2=1$. The latter says the ambient
complex structure maps the tangent plane into itself, since
orthogonal projection has lost no norm.

Taking square roots twice bounds the modulus of each top
coefficient by $\sqrt{\det(1+G)}$. Both nonzero weights must
saturate, by the triangle inequality in §1. Invariance under
the sum and difference of the two structures splits the plane
into a horizontal complex subspace and either the full vertical
two-plane or zero vertical directions. The commutator conditions
exclude every mixed flux component. The component of $G$ on
the vertical plane, when present, is $vZ$ for a real function
$v$.

No positive-dimensional open part of the cycle can be wholly
horizontal. Indeed the connection form $\xi=da+A_2-A_1$ of
(5.4), with $a$ here the fibre coordinate, would pull back to
zero. Yet $d\xi=J_2-J_1$ is definite on horizontal complex
lines for $X$, because both coefficients have the signs
chosen by $X$. The vertical rank is locally constant off the
poles, as the trace of a smooth restricted projection. Thus
the vertical plane is tangent everywhere there. This includes
the radial direction and the circle orbit.

A D2 there would be purely vertical. The ratio of the
calibrating modulus to the volume would then be $|a|<1$
with $a$ the complex coefficient of §1. The same bound
holds for a D0 off the poles. The D2 at a pole obeys
[the central flux equation](massive.md) if no strings end on
it. The pole projection is unchanged since the columns give
(B.31)–(B.32) at the north pole.

## 3. Fixing the magnetic field

On a D4 let $f X$ be the horizontal flux on its complex line.
After dividing out the vertical factor, the difference
of the squared volume and squared calibration modulus is

$$
 1+f^2-|af+\cos(2\psi)|^2
 =\big(\sin(2t)\cos(2\psi) f-\sin(2\psi)\big)^2 .
$$

Hence $f=\tan(2\psi)/\sin(2t)$. Use this same background
function in the D6 calculation. The two horizontal eigenvalues
of the D6 flux relative to $X$ are real, say $m,n$, by the
commutator conditions. Now

$$
\begin{aligned}
 &(1+m^2)(1+n^2)
 -|a(mn-1)+\cos(2\psi)(m+n)|^2\\
 &\qquad=\big(\sin(2t)\cos(2\psi)(mn-1)
                  -\sin(2\psi)(m+n)\big)^2 .
\end{aligned}
$$

Thus $(m-f)(n-f)=1+f^2>0$. The D6 horizontal calibration
coefficient becomes $(m+n)(af+\cos(2\psi))$ with $m+n\ne0$.
In both cases

$$
 e^{i\theta}(af+\cos(2\psi))
 =\frac{e^{i\theta}(1+i\cot(2t)\sin(2\psi))}{\cos(2\psi)}
 \in\mathbb R\setminus\{0\}
$$

by (A.9). The full phase therefore comes from $i(v-i)=1+iv$
up to a real sign. The fixed $\lambda$ requires **constant**
$v$ on each connected component off the poles.

## 4. Bianchi identity and the two poles

Let $y=x/x_+$ in the [analytic solution](periods.md) and
$\psi_1$ be the signed north derivative, $\psi_1^2=3x_+^4$.
Use $B=B_0+\beta$ with $B_0=F_2/F_0$, $d\beta=0$.
The metric gives

$$
 f=\psi_1 y\frac{e^{2A}}{4L^2},\qquad
 Z=-\frac{L^2}{2}\,dy\wedge\xi .
$$

The required derivative on the open set $-1<y<1$ is

$$
 \boxed{d(B_0+fX+vZ)=
 \frac{L^2}{2}(\psi_1 y^2-v)\,dy\wedge(J_1-J_2).}
$$

To compute it, use $C_{t,\psi}$ and $w_1,w_2$ as in AJTZ
(5.5)–(5.7). The coefficients of $\psi_1(B_0+fX)/L^2$ in
the order $J_1,J_2,dy\wedge\xi$ are

$$
 \left(
 -\frac{2C_{t,\psi}+(1+f^2)w_1}{4y},\
  \frac{2C_{t,\psi}+(1+f^2)w_2}{4y},\
  \frac{1+C_{t,\psi}}{2y^2}
   \left(3+\frac{2C_{t,\psi}(w_1+w_2)}{w_1w_2}\right)
 \right).
$$

Insert $f^2=x_+^4 y^2(3-x_+^4(1+y^2+y^4))/(1-x_+^4 y^2)$.
The derivative of the first entry plus the third is
$\psi_1^2 y^2/2$. The derivative of the second minus the third
is its negative. [The replay](static.py) checks these rational
identities before taking pole limits.

**D4.** The pullback of $\mathcal F-\beta$ is exactly
$B_0+fX+vZ$. The boxed three-form cannot vanish on the brane.
Indeed $J_1-J_2$ is nonzero on its horizontal line, $y$
varies along its vertical plane and $\psi_1\ne0$. This
contradicts $d\mathcal F=0$.

**D6.** A compact immersed six-cycle without boundary covers
$\mathbb{CP}^3$ since it is a proper local diffeomorphism.
The target is simply connected. Write $P$ for the remaining
horizontal form $G-fX-vZ$. Closure of $\mathcal F$ requires
the negative of the boxed expression for $dP$.
Contraction with the circle vector and Cartan's formula show
that $P$ is circle invariant. Integrating the radial equation
gives

$$
 \frac{P}{L^2}=
 \left(\frac{vy}2-\frac{\psi_1 y^3}6\right)(J_1-J_2)
   +\text{a two-form on }S^2_1\times S^2_2
     \text{ independent of }y .
$$

The second sphere collapses at $y=1$, the first at $y=-1$.
The components on a collapsing sphere and all mixed components
must tend to zero in unit-sphere coordinates by smoothness.
This also holds for $fX$ by the metric. The constant two-form
is therefore $(v/2-\psi_1/6)(J_1+J_2)$, pointwise.
At $y=0$ the two coefficients of $P$ on $J_1,J_2$ are equal.
Those of $X$ have opposite signs. Consequently the product
of the eigenvalues of $P$ relative to $X$ is nonpositive,
contradicting $(m-f)(n-f)>0$.

## 5. The charge test that the static configuration fails

In the [half-integral case](half.md), ranks $(N,N)$ and levels
$(3,-1)$, the [D4 endpoint count](page.md) is

$$
 Q(j+1)-Q(j)=j(j+2).
$$

The two fluxes $1/2,-3/2$ are separately free of string
tadpoles. Their charge difference is

$$
 \mathrm{D4}(1/2)-\mathrm{D4}(-3/2)=2H^2-H^3,
$$

where $H$ is the hyperplane class. This is precisely the vector
for charges $(-1,-3)$. Thus charge matching alone would have
allowed a pair of independent wrapped particles. The local
D4 obstruction excludes that interpretation within the static
probe equations. It does not decide the spectrum of connected
bound states, branes with electric fields, singular sources or
time-dependent embeddings.

Run `python subject/physics/abjm/static.py`. [Output](static.log).
