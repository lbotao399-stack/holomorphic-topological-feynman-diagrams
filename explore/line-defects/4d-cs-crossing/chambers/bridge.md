# A closed fourth-order Ward integral with an internal bridge

Take the second triangle in the [smoothed calculation](resistance.md),
with the two unpaired spokes at the **same** vertex, joined to the
cycle by an internal bridge. In the
[fourth-order connection](gaussian.md#4-the-full-fourth-order-formula)
its entire contribution is

$$
 \boxed{\displaystyle
        b_{\rm bridge}=\frac{3-2\zeta(3)}{23040\pi^2},
        \qquad d_{\rm bridge}=0 .}
$$

Thus the term in $e_4$ is $N^2 A\, b_{\rm bridge}$ for
$A=m^2+N(m-1)$. This is the pair sign on shape 204 associated
with the two **distinct** attachment points on the triangle.
The series $\zeta(3)=\sum_{n\ge1}n^{-3}$ is less than
$1+\int_1^\infty x^{-3}dx=3/2$, so the contribution is positive.

## The three variables off the cycle

Use lower-case letters $a,b,c,d,e,f,g,h$ locally for the eight
resistances of this graph, in the following order.

| Resistance | Edge |
|---|---|
| $a,b$ | paired spokes at 2 and 3 |
| $c,d$ | unpaired spokes at 4 |
| $e,f,g$ | triangle sides 23, 25, 35 |
| $h$ | bridge 45 |

Define
$$
 \begin{aligned}
 X&=e+f+g,\qquad H=(a+b)X+e(f+g),\\
 T&=abX+ag(e+f)+bf(e+g)+efg,\\
 Y&=(c+d)(T+hH)+cdH,\\
 F&=(T+2abX)(f^2+g^2)+2efg(af+bg).
 \end{aligned}
$$
The smoothed numerator in the first channel, with denominator
$2359296\pi^3 X\sqrt H\,Y^{7/2}$, is $96e F(c+d)^2$.
The second numerator vanishes. The [replay](bridge.py) checks
these identities by polynomial arithmetic against the original
shape and signed color weight.

Fix $e=1$ for the projective integral, retaining $e$ in homogeneous
formulas below. Put $s=c+d$ and $w=c/s$. At fixed remaining
resistances the integral is
$$
 \begin{aligned}
 \int_{(0,\infty)^3}\frac{(c+d)^2\,dc\,dd\,dh}{Y^{7/2}}
 &=\frac{2}{5H}\int_0^1dw\int_0^\infty
       \frac{s^{-1/2}ds}{(T+Hs w(1-w))^{5/2}}\\
 &=\frac{8\pi}{15 H^{3/2} T^2}.
 \end{aligned}
$$
The two beta integrals have values $4/3$ and $\pi$.
The result is $1/(46080\pi^2)$ times the four-dimensional integral
$$
                 I=\int_{(0,\infty)^4}
                      \frac{e F\,da\,db\,df\,dg}{X H^2 T^2}
                      \bigg|_{e=1}.
$$

## The four remaining integrations

Make the substitution
$$
 a=f(gx-e)/X,\qquad b=g(fy-e)/X,\qquad u=1/f,\qquad v=1/g.
$$
Then $H=fg(x+y)$, $T=f^2g^2(xy+x+y)/X$,
and $da\,db=(fg/X)^2 dx\,dy$ with $f,g$ held fixed. Put
$W=3xy+x+y$. The numerator satisfies
$$
           X F=fg\{fg(f^2+g^2)W-2e(f^3 y+g^3 x)\}.
$$
Consequently at $e=1$,
$$
 I=\int_{x,y>0}\!\frac{dx\,dy}{(x+y)^2(xy+x+y)^2}
    \int_0^ydu\int_0^xdv\,
       \frac{u^2(W-2ux)+v^2(W-2vy)}{(u+v+uv)^2}.
$$
Both summands are positive and their integrals agree by exchanging
$x,y$ and $u,v$. Integrating the first in $v$ gives
$x u(W-2ux)/(u+x+ux)$.
For fixed $x$ now set $y=xs$ and $u=xsz$.
Change $x$ to $r=(1+x)s$ with $s,z$ held fixed. This gives
$$
 I=2\int_0^\infty\frac{dr}{(1+r)^2}\int_0^r\frac{s\,ds}{(1+s)^2}
             \int_0^1 \frac{z(1+3r-2s-2z(r-s))}{1+rz}\,dz .
$$
All changes of order to here use nonnegative integrands.
For $L=\log(1+r)$, the moments of $s,s^2$ against
$ds/(1+s)^2$ and of $z,z^2$ against $dz/(1+rz)$ are respectively
$$
 A_1=L-\frac r{1+r},\quad A_2=r-2L+\frac r{1+r},\qquad
 B_1=\frac{r-L}{r^2},\quad B_2=\frac{r^2/2-r+L}{r^3}.
$$
After $t=1/(1+r)$ write $L=-\log t$.
The integrand on $0<t<1$ is
$$
 \begin{aligned}
 2\{((1+3r)A_1-2A_2)B_1+2(A_2-r A_1)B_2\}
 &=2-\frac{2L^2}{1-t}\\
 &\quad+\frac d{dt}\left(
     \frac{8tL}{1-t}+\frac{t(2-6t)L^2}{(1-t)^2}\right).
 \end{aligned}
$$
The bracket has endpoint limits zero and four. Keeping it together
avoids divergent summands. Finally by monotone convergence,
$\int_0^1 L^2\,dt/(1-t)=\sum_{n\ge1}2/n^3$.
This proves $I=6-4\zeta(3)$ and the stated answer.

~~~sh
python3 -B bridge.py | cmp - bridge.json
~~~
