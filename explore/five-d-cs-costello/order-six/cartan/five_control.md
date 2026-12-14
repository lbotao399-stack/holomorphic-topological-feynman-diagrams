# A closed five-length scalar integral

Use $x_1,x_2,x_3$ for the incident lengths in the
[triangle setting](five_lengths.md#the-five-lengths) and keep
$x,y,V,A_0,B,C$ as there. Thus for $\xi_i=x_i+a_i$ the full
determinant is
$$
 U=V(x+A+B)(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1),\qquad A=A_0+y .
$$
For positive exterior data, put $h=A_0+B$ and $K=B+C$. Then
$$
 \boxed{\displaystyle
 \frac52\int_{(0,\infty)^5}
       \frac{x_1 U_x U^4}{U^{15/2}}\,d^3x\,dx\,dy
 =\frac{4\pi}{3 B^2 V^{5/2}}
   \left(\frac{\sqrt K}{B}
   \operatorname{artanh}\frac B{\sqrt{hK}}-\frac1{\sqrt h}\right).}
$$
Here $d^3x=dx_1\,dx_2\,dx_3$ and $U_x$ denotes the partial derivative
at fixed other lengths. This tests the [sharp numerator rule](poles.md)
at individual incident degree six and total degree eleven. It is
a scalar control, separate from the physical combinations.
At $A_0=B=C=V=1$ the value is
$\frac{2\sqrt2\pi}{3}(\log3-1)$.

## Fourth length first

The integrand is $-x_1\partial_x U^{-5/2}$ and is positive.
Indeed $U$ is affine and increasing in $x$ by the cotree expansion.
Equivalently this follows by substituting the three $a_i$ in $U$.
Integrating $x$ leaves $x_1 U(0)^{-5/2}$. The arms at zero are
$0,0,c$, where $c=D/(A+B)$ and $D=KA+BC$. After removing
$[V(A+B)]^{-5/2}$, integrate $x_3$ to get
$$
 \frac23 \int_{x_1,x_2>0}
 \frac{x_1}{x_1+x_2}
    [x_1 x_2+c(x_1+x_2)]^{-3/2}\,dx_1\,dx_2.
$$
Interchanging the two lengths replaces the fraction by $1/2$
after averaging. Integrating $x_2$ gives
$\frac23\int_0^\infty (x_1+c)^{-1}(cx_1)^{-1/2}dx_1=2\pi/(3c)$.
The last integral over $A>A_0$ becomes, with $r=1/\sqrt{A+B}$,
$$
     \frac{4\pi}{3 V^{5/2}}\int_0^{1/\sqrt h}
                       \frac{r^2\,dr}{K-B^2r^2}.
$$
This gives the displayed value since $hK-B^2=KA_0+BC>0$.

## Tripod first, then the two-variable path

Write $a,b,c$ for the arms and $\Delta=ab+bc+ca$.
Define $F$ as the integral over the three incident lengths of
$x_1 U^{-5/2}$. The [tripod moments](tripod.md) give
$$
 [V(x+A+B)]^{5/2} F
 =\frac23\left(
  -\frac{\sqrt\Delta}{bc}-\frac{\alpha_1}a+
   (2/b+a/b^2)\alpha_2+(2/c+a/c^2)\alpha_3\right).
$$
One can obtain the same expression without the recurrences.
Integrate $x_1$ first. The remaining density after removing the
metric factor is
$$
 \frac{4\,d\xi_2\,d\xi_3}
 {3(\xi_2+\xi_3)^2\sqrt{\xi_2\xi_3+a(\xi_2+\xi_3)}}.
$$
Take $r=\xi_2+\xi_3$ and $d=\xi_2/r$. The radial integral starts at
$\max(b/d,c/(1-d))$. Integrating it gives
$$
 \frac8{3a}\left[
 \int_0^{b/(b+c)}\sqrt{d(1+a/b-d)}\,dd+
 \int_0^{c/(b+c)}\sqrt{d(1+a/c-d)}\,dd-\frac\pi8\right].
$$
For $\sqrt{d(L-d)}$ use the primitive
$((2d-L)\sqrt{d(L-d)}+L^2\arctan\sqrt{d/(L-d)})/4$.
At the two upper limits the angles are $\alpha_2,\alpha_3$
respectively. This gives the same formula.

Use now [the path](five_lengths.md#the-real-path) with $t,s$
and $w,H$ defined there. Let $F$ denote its pullback. Differentiating
under the integral for $x>0$ is valid since $U_x/U\le1/x$.
The full positive density in $dt\,ds$ becomes
$$
 A_s F_t-A_t F_s=\partial_t(A_s F)-\partial_s(A_t F).
$$
Indeed $A_s<0$ and the derivative with $A$ held fixed on the path
is $2tD\partial_x$. These boundary terms require no regulator.
Precisely,
$$
 A=A_0+\frac{w^2}H(s^{-2}-1),\quad
 A_s=-\frac{2w^2}{Hs^3},\quad
 A_t=-\frac{2t B^2}{H^2}(s^{-2}-1),\qquad
 0\le F\le\frac{2\pi}{3C}\frac{s^5}{V^{5/2}w^5}.
$$
The bound drops $a,b$ to zero and $c$ to $C$ in the three-length
integral. Thus $A_tF$ vanishes at both $s$ endpoints with an
integrable bound in $t$, and $A_sF$ vanishes at $t=\infty$ with
an integrable bound in $s$. At $t=0$ the arms limit to $0,0,c$
at each fixed $s>0$, so the three-length limit follows by dominated
convergence. In the angle formula one can also combine the two
linear Taylor terms of $\arctan$ with $-\sqrt\Delta/(bc)$,
leaving $-a/(c\sqrt\Delta)$. The errors tend to zero since
$|\arctan q-q|\le q^3/3$ for $q\ge0$, with $a/b$ bounded in this
limit. The $\alpha_3$ term supplies $2\pi/(3c)$.

Consequently the whole integral equals
$$
   -\int_0^1(A_s F)_{t=0}\,ds
   =\frac{4\pi}{3\sqrt h\,V^{5/2}}
       \int_0^1\frac{s^2\,ds}{hK-B^2s^2},
$$
giving the same answer. The [check](five_control.py) verifies the
Jacobian and primitive identities and contracts the 78 monomials
of $(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1)^{11}$ with the numerator
$\xi_1-a$ at two positive settings on each of the eight cores.
All four coefficient entries agree separately at all sixteen
triples. See the [receipt](five_control.json).

~~~sh
python3 -B five_control.py | cmp - five_control.json
~~~
