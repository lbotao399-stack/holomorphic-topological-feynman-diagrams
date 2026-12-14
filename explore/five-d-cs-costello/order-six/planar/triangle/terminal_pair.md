# Two remaining real parameters for the terminal star meeting one corner

Use the signed [one-corner chart](terminal_edge.md) for disks
22, 37 and 49. The result here concerns both actual insertions
$1$ and $S_2$ for each disk. We give two reductions.

* The seven integrations at fixed $a,b,x,t$ have a common
  elementary formula. The [receipt](terminal_pair.json) includes
  exact evaluations of both on the same interior slice.
* Two more integrations leave a double integral of iterated
  integrals. The initial values use at most two successive
  meromorphic integrations on a curve of genus at most one.
  The variation uses at most three successive integrations.
  Each differential descends to a curve of genus at most one.
  Their **common cover** in one family can have genus three.

A [separate hypergeometric calculation](terminal_beta.md) gives
both periods without residual quadrature, including an absolutely
convergent formula with up to eight indices.

This is a partial evaluation, leaving the two-parameter integrals
open. We specify a common limit for the separate endpoint pieces,
without requiring convergence for those pieces individually.

## A rectangle of moments

As in (5) and (6) of the chart, take the half with $b<1$.
The other half gives the same result by reflection. Set
$$
 d=1-b,\quad L_0=\frac{1-x}{1-xt},\quad
 w=\eta/\lambda,\quad H=b/L_0+d\lambda,\qquad
 W=\frac{(1-x)(1-rt)}{\tau},\qquad D=1-wH.
$$
Here $r=a(1-b)/(b(1-a))$, $\tau=1-t(x+(1-x)r)$.
The rectangle is
$$
 0<w<W,\qquad H_0=b/L_0<H<H_1=b/L_0+d .
$$
The Jacobian from $\lambda,\eta$ supplies $\lambda/d$
in $dH\,dw$. Put
$$
 F=\lambda(1-\lambda)J_0\mathcal P(s,y),\qquad
 E=D^2((1+y)(1+ay)(1+by))^2 S_2
$$
using exactly the polynomial $\mathcal P$ in (6).
Both are polynomials in $H,w,u,v,z,s,y$. In fact
$\eta=w\lambda$, so the denominators in $L,M$ cancel as
shown there. The position of the mark is $Y_R=sY+(1-s)B$.
Write the remaining positions as
$$
 \frac{Y'+yY_R}{1+y},\quad
 \frac{a(Y'+yY_R)+(1-a)U'}{1+ay},\quad
 \frac{b(Y'+yY_R)+(1-b)V'}{1+by}.
$$
The terms with $D$ in the denominator in $Y',U',V'$ all
multiply the same vector $Y-V_0$. Thus two of them never survive
a face determinant. This proves the single $D$ clearing per face.

Take $k=0,1$ for the two insertions and $n=4+2k$. Apply to
$FE^k$ the ordinary unit moments in $u,v,z$, the rule
$s^j\mapsto2/(5+2j)$, and the rational partial fractions in
$y$ against
$$
 \frac{dy}{\pi\sqrt y\,((1+y)(1+ay)(1+by))^{3+2k}} .
$$
Call the resulting polynomial $\sum_{j,m} c_{jm}H^jw^m$.
Writing $U=1-b+rb$ and $a=rb/U$, its coefficients split as
sums of rational functions times one of
$$
                 1,\qquad 1/\sqrt b,\qquad \sqrt{U/b}/\sqrt r .
                                                               \tag{1}
$$
Indeed each partial fraction gives just one inverse square
root. The only finite $b$ poles from the rational operations so
far are $0,1$ and $U=0$, because $a-b=(r-1)b(1-b)/U$.
We may omit the null case $r=1$.

For $H=H_i$ define the integral from the origin
$$
 R_{jm}(H,W)=\int_0^H\int_0^W
               c^j w^m(1-cw)^{-n-1/2}\,dw\,dc .
$$
The seven-fold result against $da\,db\,dx\,dt$ is
$$
 \boxed{
 \frac{(1-a)d^2 t\sqrt{r x(1-x)\tau}}{2\pi b(1-xt)}
 \sum_{j,m}c_{jm}\big(R_{jm}(H_1,W)-R_{jm}(H_0,W)\big).
 }                                                             \tag{2}
$$
To evaluate, put $D_i=1-H_i W$, $z=H_i W$ and
$$
 A_j(z)=\int_0^z v^j(1-v)^{-n-1/2}dv
 =\sum_{l=0}^j \frac{2(-1)^l\binom jl}{2l-2n+1}
                  (1-D_i^{l-n+1/2}).
$$
Applying $H\partial_H-W\partial_W$ gives the first rule,
and integration in $H$ gives the second:
$$
 \begin{aligned}
 R_{jm}&=\frac{H_i^{j-m} A_m(z)-W^{m-j} A_j(z)}{j-m}
                                      && (j\ne m),\\
 R_{jj}&=\int_0^z A_j(v)\,dv/v .
 \end{aligned}                                                \tag{3}
$$
In the second rule put $s'=\sqrt{1-v}$. For each odd integer $p$
the resulting term uses $s'(1-(s')^p)/(1-(s')^2)$.
At $p=1$ this is $1-1/(1+s')$ and the increment from
$p$ to $p+2$ is $(s')^{p+1}$. Hence only constants, odd powers
of $\sqrt{D_i}$ and $\log((1+\sqrt{D_i})/2)$ occur.
Importantly the log terms never have $H_i$ in their rational
denominators, since only diagonal moments have logs.

## Separating the two shapes

Replace $a$ by $r$, with derivative $b(1-b)/U^2$. Use
$0<x<1$, $0<t<\min(1,1/r)$. The two endpoint radicals have
the different shapes
$$
 \begin{aligned}
 D_0&=1-b+bJ,& J&=\frac{rxt(1-t)}\tau,\\
 D_1&=C I,& C&=\frac{x(1-t)}\tau,\qquad I=1-b+brt .
 \end{aligned}                                                \tag{4}
$$
At fixed $r,t$, $J$ increases from zero to $rt$ as $x$
goes from zero to one. To use different integration orders,
fix $r$ and work on
$$
 \epsilon<J<rt-\epsilon,\qquad rt<\min(r,1)-\epsilon,\qquad
                        \epsilon<b<1-\epsilon .               \tag{5}
$$
In particular both endpoint pieces have ordinary integrals
there. Add them with the signs of (2) before taking
$\epsilon\downarrow0$. This recovers the physical integral
for almost every $r$ by absolute convergence and Fubini.
Alternatively apply the same exhaustion inside the full
$r$ integral. Integrating first over a closed subinterval of
$r>0$ avoiding one and then exhausting those intervals also works.

For endpoint zero hold $r,J$ fixed. Set $T=1-J+J/r$. Then
$$
 x=\frac{J(1-rt)}{rt(T-t)},\quad
 1-x=\frac{(1-t)(rt-J)}{rt(T-t)},\quad
 \tau=\frac{(1-t)(1-rt)}{T-t},\quad
 \frac{\partial x}{\partial J}=\frac{(1-rt)(1-t)}{rt(T-t)^2}.
$$
The only remaining square class in $t$ is
$(rt-J)/(T-t)$ from $x(1-x)\tau$. The finite $b$ poles are
fixed, since $H_0$ contributes only $b=0$ and $D_0$ is fixed.
Thus each term separates into a $b$ integral and a conic $t$
integral. The latter is rationalized by the square root itself.
The $b$ integral uses at most a single logarithm in addition
to an algebraic differential. Each term lives on the cover
generated by $\sqrt{D_0}$ and at most one of $\sqrt b$ and
$\sqrt{bU}$ from (1). These are two quadratic covers with at
most four branch places in union, so the connected cover has
genus at most one. Write the logarithm as its lower endpoint
value plus the integral of its logarithmic differential. This
uses length at most two. The remaining parameters are $r,J$.

## A moving pole at endpoint one

Fix $r,t$ instead. The factor $I$ in (4) now has fixed shape.
In the $b$ integrals the only new moving pole is
$$
 p=-\frac{1-x}{x(1-t)},\qquad H_1(p)=0 .
$$
It never lies in the integration interval. Treat each class
$Q=1,b,bU$ separately, so the factors in (1) are rational
multiples of $1/\sqrt Q$ at fixed $r$. For the algebraic terms
we need only meromorphic differentials of the form
$$
                 \frac{R(b,x)\,db}{Y(b)},\qquad
       Y^2=F_*(b)=Q I^e,\qquad e=0,1                          \tag{6}
$$
and scalar factors rational in $x,\sqrt C$. Here $R$ is rational
with parameters $r,t$. Partial fractions separate fixed terms,
whose definite integrals are constants, from poles at $p$.
Write $l=\epsilon$, $h=1-\epsilon$. Use the normalized integral
$$
 T_*(p)=\int_l^h\frac{Y(p)}{Y(b)(b-p)}\,db .
$$
Direct differentiation gives
$$
 \frac{dT_*}{dp}=
 \frac1{Y(p)}
 \left(-\left[\frac{Y(b)}{b-p}\right]_l^h+
    \frac{[b^3]F_*}{2}\int_l^h\frac{b-p}{Y(b)}\,db\right).
                                                               \tag{7}
$$
Indeed after adding the exact differential, the numerator
$F_*(p)-F_*(b)+(b-p)(F_*'(p)+F_*'(b))/2$
equals $[b^3]F_*\,(b-p)^3/2$ since the degree is at most three.
Higher poles come by successive differentiation of
$T_*/Y(p)$, never increasing the number of integrations.
Thus a meromorphic integral on the fixed curve initializes
$T_*$ and one integration in $x$ transports it.

For the log terms the rational prefactors are sums of
separated $b$ and $x$ factors by (3). Put
$$
 J_R(x)=\int_l^h \frac{R_0(b)}{\sqrt Q}
                 \log((1+\sqrt{CI})/2)\, db .
$$
One initial value needs at most length two on the cover of
$\sqrt Q,\sqrt I$, of genus at most one as above. Its derivative
is
$$
 J_R'(x)=\frac{C'}{2C}\int_l^h\frac{R_0(b)}{\sqrt Q}
                     \frac{CI-\sqrt{CI}}{CI-1}\,db .
$$
Since $1-CI=WH_1$, both resulting terms have exactly the pole
support of (6). Applying (7), transporting the logarithm, then
integrating the outer factor in $x$ gives length at most three.
Take an initial point in each open interval of separated poles.
If $p$ meets a fixed pole or a branch point, take the combined
one-sided limits. The original $b$ integrands are smooth in $x$
across such collisions since $p<0$. No isolated divergent piece
is assigned its own value.

To see the field bound, note
$$
 I(p)=\frac\tau{x(1-t)},\qquad
 U(p)=\frac{1-xt-r(1-x)}{x(1-t)} .
$$
All $x$ differentials for a chosen $Q$ use at most the roots of
$$
             x(1-x)\tau,\qquad \tau/x,\qquad Q(p).
$$
This list includes the outer factor in (2), both $\sqrt C$
and $\sqrt{I(p)}$, and the normalizations in (7).
The branch places are among zero, one, infinity and the two
zeros of $\tau,1-xt-r(1-x)$. With degree at most eight and
ramification indices two, Riemann–Hurwitz gives genus at most
three. Each meromorphic differential is a sum of rational
multiples of products of the three indicated roots, by reducing
squares. Each product by itself has an even number of branch
places, hence at most four. Its differential descends to a curve
of genus at most one. This last assertion applies to individual
letters, without asserting that a whole iterated integral lies
on one elliptic curve. The remaining parameters are $r,t$.

## Seven-fold controls

At $a=1/4$, $b=25/36$, $x=t=3/8$ the two endpoint roots
are $9/16,5/16$. Formula (2) therefore gives, on this ordered
half for each insertion,
$$
               \frac{\sqrt{363/12800}}\pi
                         (A+B\log(21/25)).
$$
The [program](terminal_pair.py) stores the rational pairs
$[A,B]$ in the signed rows. For the unit insertion this is
$$
 \left(
 -\frac{16149391719144390024789248053}{512569544397314498746122240000},
 -\frac{14252807914704613662169}{78091154199744086016000}
 \right).
$$
There are 21 and 50 nonzero rectangle moments respectively.
The program compares the two polynomial numerators with the
original formulas at 31 other choices of the seven variables.
For an independent interval check on (3) it sums
$$
 H_i^{j+1} W^{m+1}
 \sum_{l\ge0}\frac{(n+1/2)_l(H_i W)^l}
                        {l!\,(j+l+1)(m+l+1)}
$$
where the subscript denotes a rising factorial. From $l=N$
onward the ratio is bounded by
$H_i W(1+(n-1/2)/(N+1))<1$ at $N=2048$.
The omitted tail is enclosed by the geometric bound.
The script checks the two resulting interval overlaps, strict
positivity and the rational-function identities of (4) and (7).

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B terminal_pair.py | cmp - terminal_pair.json
~~~
