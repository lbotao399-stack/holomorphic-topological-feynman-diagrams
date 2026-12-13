# The split bare coefficients for placements 3 and 5

Use the [separated-source conventions](separated.md) with $k=2h+1$
layers, $h$ odd, the two innermost sources on distinct paths and
two distinct ordinary marked edges. In the canonical chart the bare
coefficient of $c^{h+2}d$ for placement 3 and that of $c^{h+2}$ at
$d=0$ for placement 5 are **strictly negative at every such depth**.
The [exact check](exceptional.py) verifies the polynomial factorizations
and both Jacobians. The sign argument works for all odd $h$.

## The five unscaled resistances

Write $t_i=T_i$ in the order $01,02,03,12,13,23$. For the five edges
other than $03$ group the cubic monomials as
$$
 A=t_0t_3t_5,\quad B=t_0t_1(t_3+t_4+t_5),\quad
 C=t_4t_5(t_0+t_1+t_3),\quad D=t_1t_3t_4.
$$
The tetrahedral polynomial is $U=H+t_2G$ with
$$
 H=A+B+C+D,\qquad
 G=(t_0+t_1)(t_4+t_5)+t_3(t_0+t_1+t_4+t_5).
$$
For placement 3, with marked edges $12,23$ and ordinary tail
variables $r,s$, define
$$
 M=(A-D)r-(A+C)(1-s),\qquad F=(A-D)r-(A+C)s+B+D .
$$
In the [two exterior products](core.py) one has $N=cM$, and $b$
is independent of $d$. The coefficient $[c^2d]a$ is affine in $y$
and divisible by $z$. Its first-arm difference power after including
the measure is $h+1$, even. Reflect both innermost tails and exchange
each near and far lead to replace $y$ by $1-y$ under the integral.
The remaining factors after extracting $z$ are unchanged. The mean gives
$$
 [c^2d]a\big|_{y=1/2}=-t_2^3 t_3t_5 z\,M F .
$$
The minus sign cancels the negative split share. All first-arm
integrals remaining after removal of the powers of $t_2$ are strictly
positive. Thus the required sign is that of the integral with density
$$
  t_3t_5 M^{h+1}F\,\frac{t_2^{5/2}}{(H+t_2G)^{h+11/2}} .
$$
Here and below the resistance measure removes the common scale and
the ordinary tails range over the unit square. Use a gauge on the
five other resistances. Integrating $t_2$ gives the positive factor
$\mathrm B(7/2,h+2)$ and the new density
$$
 t_3t_5 G^{-7/2}(M/H)^{h+1}(F/H).
$$

## Ordered voltages and the ordinary tail integral

Send unit current from vertex zero to vertex three in the remaining
five-edge network. Its resistance is $H/G$. Fix this resistance at one
and ground vertex three. Denote the potentials at vertices one and two
by $p,q$. They are $(C+D)/H,(A+C)/H$, respectively. Both are in the
open unit interval. First take $p<q$. Write $x,w$ for the currents on
$01,23$. Then $f=1-x-w$ flows from vertex two to vertex one. The chart is
$$
 (t_0,t_1,t_3,t_4,t_5)=
 \left(\frac{1-p}{x},\frac{1-q}{1-x},\frac{q-p}{f},
       \frac{p}{1-w},\frac{q}{w}\right),\qquad x,w,f>0.
$$
Ohm's law and conservation recover the five resistances and the
potential solution uniquely, with the opposite ordering obtained by
swapping vertices one and two. The equality locus has measure zero.
For $P=x(1-x)f(1-w)w$ the radial-first absolute Jacobian in
$p,q,x,w$ is $G/P$ and
$$
 PG=xw(q-p)+f q(1-p).
$$
Both identities follow by substitution and differentiation in the
linked check.

For $m=h+3$ even and $\delta=q-p$, the ordinary tail integral is
$$
 I(p,q)=\int_0^1\!\!\int_0^1
 (\delta r-q(1-s))^{m-2}
 (\delta r+q(1-s)+1-2q)\,dr\,ds .
$$
The mixed derivative in $a,b$ of
$(a-b)^m(a+b+1-2q)$ is $-m(m-1)(a-b)^{m-2}(a+b+1-2q)$.
Use $a=\delta r,\ b=q(1-s)$ at the four corners, and put
$L(y)=y^m(1-y)$. This yields
$$
 m(m-1)\delta q I(p,q)=L(q)-L(p)+(1-q-p)\delta^m .
$$
In the other chamber swapping vertices one and two interchanges
$p,q$ and replaces $t_5$ by $t_4$. Accordingly
$m(m-1)\delta p I(q,p)=L(q)-L(p)-(1-q-p)\delta^m$.
Up to a positive constant the combined integral now has density
$$
 \frac{G^{-5/2}}{Pf}
 \left[
  \left(\frac1w+\frac1{1-w}\right)(L(q)-L(p))+
  \left(\frac1w-\frac1{1-w}\right)(1-q-p)\delta^m
 \right].
$$
At fixed $x,w$ reflect $(p,q)$ to $(1-q,1-p)$. This preserves
$\delta$ and $q(1-p)$, hence $G$. The second summand integrates
to zero.

## Strict sign from the voltage ratio

For fixed $x,w$ put
$$
 t=\frac{p(1-q)}{q(1-p)},\qquad u=\frac q{1-q},
 \qquad W=q(1-p).
$$
Now $0<t<1$, $u>0$, $q=u/(1+u)$ and $p=tu/(1+tu)$.
We have $\delta=(1-t)W$,
$G=W(xw(1-t)+f)/P$ and $dp\,dq=W^2\,dt\,du/u$.
The remaining $u$ integral at fixed $t,x,w$ is
$$
 \int_0^\infty (L(q)-L(p))\,W^{-1/2}\,\frac{du}{u}.
$$
Use $y=q$ in the first term and $y=p$ in the second. Both integrals
converge at their endpoints. Their difference is
$$
 \int_0^1
 \frac{y^{m-1}}{\sqrt{y(1-y)}}
 \left(\sqrt{1-y+ty}-\sqrt{y+t(1-y)}\right)dy .
$$
Pair $y$ and $1-y$ on $1/2<y<1$. The bracket is strictly negative
there, while $y^{m-1}-(1-y)^{m-1}$ is strictly positive. This proves
the sign. The angular integrals can be taken at fixed $x,w$ because
the initial coefficient is absolutely integrable by the
[scalar bounds](README.md). The reflection and the two elementary
integrations above thus require no regularized terms.

## Placement 5 and a rectangle integral

Here the marked edges are $02,13$. Keep $A,B,C,D,G,H$ as above and set
$$
 W=H-(B+D)(1-r)-(C+D)s,\qquad V=D U(1-r)s .
$$
The transverse numerator is now $N=-cW$. The same reflection permits
$y=1/2$ in the affine coefficient of $c^2d^0$ after extracting $z$.
Both exterior products contribute. The exact identities are
$$
\begin{aligned}
 2[c^2d^0]a\big|_{y=1/2}
  &= z t_2^3 t_1t_4\big(4V-W(2(C+D)s+t_2G)\big),\\
 b&=-c^3 z^2 t_2^4 t_1t_4\,VW.
\end{aligned}
$$
Indeed these follow by coefficient comparison in the linked check.
Combining $aN^h/Z^{h+1}$ and $2h bN^{h-1}/Z^{h+2}$ adds $4hV$ to
the bracket. The odd power of $-W$ cancels the negative split sign.
Again the $t_2$ weight is $t_2^{5/2}/(H+t_2G)^{h+11/2}$. With
$\ell=h+1$ even, the ratio of the first $t_2$ moment to the zeroth
is $7H/(2\ell G)$ by the beta integral.

At fixed five other resistances make the change of variables
$$
 u=\frac{B+D}{H}(1-r),\qquad v=\frac{C+D}{H}s,\qquad
 m=1-u-v,\qquad \alpha=\frac{DH}{(B+D)(C+D)} .
$$
Both side lengths of the resulting rectangle are strictly between
zero and one. We have $W=Hm$ and
$(B+D)(C+D)-DH=BC-AD=t_0t_1t_4t_5 G>0$, hence $0<\alpha<1$.
After removing positive factors the integral on the rectangle is
$$
 (4\ell+14)\alpha\int uv m^{\ell-1}
   -2\int v m^\ell-\frac7{2\ell}\int m^\ell .
$$
This expression allows either sign of $m$.

Write $I=\int m^\ell>0$, $I_u=\int u m^\ell$ and
$I_v=\int v m^\ell$, and let $J=\int uv m^{\ell-1}$.
Integrating the derivatives of $uv m^\ell$ first in $u$ and then,
separately, in $v$ gives nonnegative boundary terms
$$
 B_u=I_v-\ell J,\qquad B_v=I_u-\ell J .
$$
The divergence of $(u,v)m^{\ell+1}$ integrates to
$2I-(\ell+3)(I_u+I_v)$. Its outer boundary integrals are bounded
below by $-B_u-B_v$ since $m\ge-v$ on the right edge and $m\ge-u$
on the upper edge. Therefore
$$
 2I\ \ge\ 2\ell(\ell+3)J+(\ell+2)(B_u+B_v).
$$
If $J\le0$ the required sign follows directly. Otherwise use
$I_v\ge\ell J$ and $\ell(\ell+3)J\le I$. The rectangle integral is
at most
$$
 (2\ell+14)J-\frac7{2\ell}I
 \ \le\ \frac{7-3\ell}{2\ell(\ell+3)}I<0
 \qquad(\ell\ge4).
$$

The remaining case $\ell=2$ is the [original six-loop graph 9](../kernels.json).
After removing $\pi^3$ its coefficient is
$$
 \frac{69511}{1886068800000}-\frac{37\pi^2}{9754214400}
 <-\frac{343749011}{608491060531200000},
$$
using $\pi>223/71$. This completes the proof at all even loop counts
in the exceptional split family.

## Replay

~~~sh
python -B exceptional.py
~~~
