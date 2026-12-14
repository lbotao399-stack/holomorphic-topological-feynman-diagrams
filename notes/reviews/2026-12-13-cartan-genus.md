# The third angle by a circular integral

This gives an independent derivation of the [third angular
moment](../../explore/five-d-cs-costello/order-six/cartan/genus.md#three-elementary-integrals)
and a closed two-length check involving dilogarithms.

## A fixed shape parameter

Use the notation $A,B,C,h,D,p,Q$ there, with positive lengths.
Write $k_0=p/\sqrt h$, $a=A/\sqrt D$ and $b=B/\sqrt D$.
Substitute $r=\sqrt{h/Q}$ and use the complement identity
$\alpha_3=\pi/2-\alpha_1-\alpha_2$. This gives
$$
 K_3=\pi\arctan k_0-J(a)-J(b),\qquad
 J(a)=2k_0\int_0^1 \frac{\arctan(a\sqrt{1-r^2})}{1+k_0^2r^2}\,dr.
$$
Vary $a$ keeping $k_0$ fixed. The differentiated integrand is
bounded by $2k_0$. With $r=\sin\theta$ one finds
$$
 J'(a)=2k_0\int_0^{\pi/2}
 \frac{\cos^2\theta\,d\theta}
 {(1+k_0^2\sin^2\theta)(1+a^2\cos^2\theta)}.
$$
Multiplying the integrand without $2k_0$ by $k_0^2(1+a^2)+a^2$
splits it into
$(1+k_0^2)/(1+k_0^2\sin^2\theta)-1/(1+a^2\cos^2\theta)$.
The substitution $\tan\theta$ integrates both, giving
$$
 J'(a)=\pi k_0\frac{\sqrt{1+k_0^2}-1/\sqrt{1+a^2}}
 {k_0^2(1+a^2)+a^2},\qquad
 \frac{J(a)}\pi=
 \arctan\frac{a\sqrt{1+k_0^2}}{k_0}
 -\arctan\frac{a}{k_0\sqrt{1+a^2}}.
$$
The primitive vanishes at zero. For $a,b$ the first two tangents
are $\sqrt{A/B},\sqrt{B/A}$ and the angles sum to $\pi/2$.
Consequently
$$
 \frac{K_3}{\pi}=\arctan\sqrt{\frac{AB}{C(A+B)}}
 +\arctan\sqrt{\frac{AC}{B(A+C)}}
 +\arctan\sqrt{\frac{BC}{A(B+C)}}-\frac\pi2.
$$
This also makes symmetry in the three arms explicit. At $A=B=2$,
$C=1$ the three angles are $\pi/4,\pi/6,\pi/6$, so $K_3=\pi^2/12$.

## Fifth length and conic checks

For the factor $1/p$ use $u=\sqrt A$. The first and second
angles above then involve $\sqrt{u^2+B}$ and $\sqrt{u^2+C}$
separately. The third angle is already an arctangent of a rational
function of $u$. For $K_1,K_2$ the argument follows from
$D+A^2=(A+B)(A+C)$ and $D+B^2=(A+B)(B+C)$ after
$u=\sqrt{A+B}$. In the former case the only other root is
$\sqrt{u^2+C-B}$. Adding this root to $u$ gives a strictly
increasing parameter even for $C<B$ because $u^2+C-B=A+C>0$.
At $C=B$ it gives $2u$. The reciprocal radical
$1/\sqrt{D h}$ in the algebraic part uses
$D/h=B+C-B^2/h$ with positive derivative in $A$. Higher
partial fractions at coincident shifts may use the common
cutoff in $A$ before taking the constant term. These checks
confirm the separate rational parametrizations in all positive
cases.

## A dilogarithmic control

Let $B=C=1$, $A_0=1/2$ and $r_*=2-\sqrt3$. Then
$$
 \boxed{\displaystyle
 \int_{1/2}^\infty\frac{K_3(A)\,dA}{\sqrt A(1+2A)}
 =\pi\sqrt2\left(
 \frac{3\pi^2}{32}+\frac{\log r_*\log2}2
 -\operatorname{Li}_2(r_*)+\frac14\operatorname{Li}_2(-r_*^2)
 \right).}
$$
Indeed $\tan\phi=\sqrt{2A}$ changes the measure to
$\sqrt2\,d\phi$, and
$K_3/\pi=2\arcsin(\sin\phi/\sqrt2)-\phi$. Put
$$
 F(\lambda)=\int_{\pi/4}^{\pi/2}\arcsin(\lambda\sin\phi)\,d\phi,
 \qquad 0\le\lambda\le 1/\sqrt2.
$$
The derivative under the integral is bounded by $\sqrt2$.
Integration in $\cos\phi$ gives
$\lambda F'(\lambda)=
\operatorname{arsinh}(\lambda/\sqrt{2(1-\lambda^2)})$.
Set this equal to $\log q$. Then
$\lambda=(q^2-1)/\sqrt{1+q^4}$, with $1\le q\le r_*^{-1/2}$.
Integration by parts in $\int\log q\,d\log\lambda$ gives
$$
 F(1/\sqrt2)=\left[
 \log q\log\lambda-\tfrac12\operatorname{Li}_2(q^{-2})
 +\tfrac18\operatorname{Li}_2(-q^{-4})\right]_{1}^{r_*^{-1/2}}.
$$
The lower product of logs has limit zero. Substituting
$\operatorname{Li}_2(1)=\pi^2/6$ and
$\operatorname{Li}_2(-1)=-\pi^2/12$ into
$\pi\sqrt2(2F(1/\sqrt2)-3\pi^2/32)$ proves the claim.

The [replay](2026-12-13-cartan-genus.py) checks eleven rational
identities. Separately it compares direct circular quadrature
against the signed angles on the eight large triangle controls
at $y=1$, the special case $A=B=2,C=1$ and equal unit arms.
For the two-length example it compares the angle integral to the
dilogarithms. The integrator permits analytic continuation only
in the arctangent strip or arcsine disk as applicable. The
[receipt](2026-12-13-cartan-genus.json) records common unique
floors after multiplication by $10^{70}$, using 360-bit balls.

~~~sh
python3 -B notes/reviews/2026-12-13-cartan-genus.py | cmp - notes/reviews/2026-12-13-cartan-genus.json
~~~
