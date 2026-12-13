# The opposite-minor face at $t=0$

Use $G,Q,Y$ of [the common chart](swap.md), and form $T=\partial_tG$ **before** setting $t=0$. In this note the density denominator is
$$
 D=G^3 Q\sqrt{YT}.
$$
The normal numerator of the [identity calculation](identity.md), averaged under $(x,v,z,s)\mapsto(v,x,s,z)$, gives the integral
$$
 I_t=\int_{\rm pr,\,t=0}\frac{x^2v^2[xs^2+vz^2+3(x+v)sz]}{D}
 =\boxed{\frac{15\pi^2}8-18}.
$$
The outward sign and factor $1/6$ are applied later in the identity calculation.

## A second divergence

The five degree-eight polynomials $P_i$ in [t-field.json](t-field.json) use the exponent order $x,y,z,s,v$. Divide the integer coefficient by the listed scale. In five variables the replay in [identity.py](identity.py) checks the following polynomial divergence after clearing denominators, along with the same strict prefix inequalities as in [the swap proof](swap.md#2-a-polynomial-divergence-and-its-boundary).
$$
 \operatorname{div}(P/D)=x^2v^2[xs^2+vz^2+3(x+v)sz]/D.
$$
The only nonzero normal traces are
$$
\begin{aligned}
 P_y|_{y=0}&=3s v^2 x z(v+x)(7sx+11sz-14xz),\\
 P_z|_{z=0}&=v^2 x^3 y(8s^2-sv-15sy-vy).
\end{aligned}
$$
Write $I_{ty},I_{tz}$ for the integrals of these two traces divided by $D$ on their respective faces. The sign of the outward normal gives $I_t=-I_{ty}-I_{tz}$.

## The face $t=y=0$

Take reciprocal coordinates $a,b,c,d$ of $x,z,s,v$ with $a+b+c+d=1$. Then
$$
 G=\frac1{abcd},\quad
 Y=\frac{(a+b)(c+d)}{abcd},\quad
 T=\frac{(a+d)(b+c)}{abcd},\quad Q=\frac{a+d}{ad}.
$$
The reciprocal Jacobian is $(abcd)^{-2}$. Thus
$$
 I_{ty}=\int_{a+b+c+d=1}
 \frac{(33a+21b-42c)\,da\,db\,dc}
 {\sqrt{(a+b)(c+d)(a+d)(b+c)}} .
$$
The density is invariant under cyclic permutation of $a,b,c,d$, so each variable averages to $1/4$. Its mass is the [alternating cycle moment of degree zero](../ring.md#exact-moments-and-convergence). This calculation gives
$$
 I_{ty}=3\left(\frac{\pi^2}{2}-4\right).
$$

## The face $t=z=0$

Use $s+v=1$. Then $Y=x$, $G=x(y+vs)$ and $T=x(s+y)+vs+y$. The $x$ integral, with $y,v$ fixed, is
$$
 \int_0^\infty\frac{dx}{(x+y+v)\sqrt{x[(s+y)x+vs+y]}}
 =\frac{2}{y\sqrt{y+v}}\operatorname{arsinh}\frac{y}{\sqrt{y+vs}}.
$$
Indeed put $a=\sqrt{x(s+y)/[(s+y)x+vs+y]}$ and use $(s+y)(y+v)=vs+y+y^2$.

For the remaining variables set $L=\sqrt{y+v}$ and $r=v/L$. Hence $0<r<1,\ r<L<1/r$. Write
$$
 C=1-r^2,\qquad
 d=L^2-2rL+1,\qquad
 \phi=\operatorname{arsinh}\frac{L-r}{\sqrt C}.
$$
Substitution gives
$$
 I_{tz}=\int_0^1 dr\int_r^{1/r}dL\
 \frac{4r^2}{C^3}\left(\frac8{L^3}-\frac{2r}{L^2}
                   -\frac{5r^2+15}{L}+14r\right)\phi .
$$
To integrate the logarithmic term on this curved domain use the two rational functions
$$
 F=\frac{4r^2}{C^3}(-4/L^2+2r/L+14rL),\qquad
 H=-\frac{20r^3}{LC^2}.
$$
The multiplier of $\phi$ is $\partial_L F+\partial_r H$. Also
$$
 \partial_L\phi=d^{-1/2},\quad
 \partial_r\phi=(Lr-1)/(C\sqrt d),\quad
 \phi|_{L=1/r}=\operatorname{arcosh}(1/r)=f(r).
$$

Truncate $r<\rho<1$ until both boundary contributions have been combined. The lower edge $L=r$ has $\phi=0$. The $r=0$ endpoint contributes zero since $H$ has its cubic factor and the integral of $\phi/L$ grows at most quadratically in $\log(1/r)$. The upper edge contributes $(F+H/r^2)_{L=1/r}f(r)$. Combining this with the interior derivatives of $\phi$ uses $f(r)=\int_r^{1/r}dL/\sqrt d$. The rational identity
$$
 C^3\left[(F+H/r^2)_{L=1/r}-F-H\frac{Lr-1}{C}\right]
 =20r^2[C-3r(L-r)]+d(4r^3/L+16r^2/L^2)
$$
leaves elementary $L$ integrals. In particular,
$$
 \int_r^{1/r}\frac{\sqrt d}{L}dL
 =\int_r^{1/r}\frac{\sqrt d}{L^2}dL
 =\sqrt C(1/r-1)+(1-r)f(r)
$$
by inversion of $L$ and the antiderivative of $(L-r)/\sqrt d$. Hence the truncated answer is
$$
 \int_0^\rho \big[A(r)f(r)+B(r)\sqrt C\big]dr
 +\int_\rho^{1/\rho} H(\rho,L)\phi(\rho,L)\,dL ,
$$
where
$$
 A(r)=\frac{12r^2(1-r)(3+2r)}{C^3},\qquad
 B(r)=\frac{4r(1-r)(4-14r)}{C^3}.
$$

For this last integration put
$$
 R(r)=\frac{21r^2+33r+6}{2(1-r)(1+r)^2}-3,\quad
 m=\sqrt{\frac{1-r}{1+r}},\qquad
 V(m)=\frac{23m^3}4-\frac{133m}4-\frac5{2m}.
$$
Then $A=R'-27/(2C)$, $f'=-1/(r\sqrt C)$ and
$$
 dV=(R/r+BC)\,dr/\sqrt C.
$$
Consequently the first term of the truncated answer is
$$
 [R f+V]_{0}^{\rho}-\frac{27}{2}\int_0^\rho f(r)\frac{dr}{1-r^2}.
$$
The lower limit of $Rf+V$ is $-30$. At the upper limit $Rf+V=5/m+O(m)$ as $m\downarrow0$, using $f=2\operatorname{artanh}m$. On the remaining boundary use $L=\rho+(1-\rho^2)b/\rho$ with $0<b<1$. Taylor's formula uniformly on this interval gives
$$
 \int_\rho^{1/\rho}H\phi\,dL
 =-\frac{10}{\sqrt{1-\rho^2}}+O(\sqrt{1-\rho^2})
 =-5/m+O(m).
$$
Thus the two upper terms cancel in the limit. Finally $r=1/\cosh u$ gives
$$
 \int_0^1 f(r)\frac{dr}{1-r^2}
 =\int_0^\infty \frac{u\,du}{\sinh u}
 =2\sum_{j\ge0}(2j+1)^{-2}=\frac{\pi^2}4 .
$$
We obtain $I_{tz}=30-27\pi^2/8$, proving the stated $I_t$.

[Primitive checks](t.py) · [Receipt](t.json) · [Identity coefficient](identity.md)
