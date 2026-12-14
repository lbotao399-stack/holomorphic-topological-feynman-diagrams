# An individual three-vertex Wilson path and its mixed partner

Take the [perpendicular fourth-order convention](../assembly.md#perpendicular-coefficient)
and remove color and $\hbar^4/z^4$. Define $l=\log 2$,
$L_j=\operatorname{Li}_j(1/2)=\sum_{n\ge1}2^{-n}/n^j$.
For the [three-vertex path](../path_right.md) with the center
**between** the two leaves on the longer line, the scalar is
$-3J/(32\pi^2)$, where
$$
 \boxed{\displaystyle
 J=\frac{367\pi^4}{2880}-\frac{33\pi^2}{64}
 -\frac{91\zeta(3)}{96}-\frac{23l}{6}-\frac{259}{48}
 +\frac{l^4}{4}+l^2 L_2+2l L_3+2L_4 .}                       \tag{1}
$$
This covers either order on the shorter line, and either choice
of the longer line. The [paired graph](../paired.md) with the direct
exchange first on both lines and the leaf orders agreeing has
scalar $-A$ with
$$
 A=\frac{3}{32\pi^2}\left(
 J-\frac{5\pi^4}{48}-\frac{7\zeta(3)}{12}
 +\frac{23\pi^2}{72}+\frac{15}{2}\right).
$$
The same holds with the direct exchange last on both lines.
Reversing the second line's order changes the sign and reverses
the positions on that line. The formula for $A$ uses the
[swap integral identity](swap.md), proved directly on the heat
integrals. That identity alone gives only a difference of two
unknown values.

## Separate divergence for the path

Use $x,y,z,s,v,t$ for the six resistances of
[the common chart](swap.md#1-a-common-six-edge-calculation),
including $Q=x+y+v$, $W=s+t+v$, $G$ the determinant there,
$Y=\partial_y G$, $Z=\partial_z G$. In this chart $z$ denotes a
resistance. Write $F_J$ for the path numerator there. Then
$$
 J=\int_{\rm pr}\frac{F_J}{G^3QY^{3/2}\sqrt Z},\qquad
 \operatorname{div}\frac{P}{G^3Q\sqrt{YZ}}
 =\frac{3F_J}{G^3QY^{3/2}\sqrt Z}.
$$
The new [vector field](adjacent-field.json) is specified in
the same monomial encoding as in the swap computation, with
integer entries divided by $1440$. The [replay](adjacent.py)
checks the second identity after multiplication by
$2G^4 Q^2 (YZ)^{3/2}$ and checks every monomial on the
[proper small-edge sets](swap.md#2-a-polynomial-divergence-and-its-boundary).
All required strict margins are at least $1/2$. The same
compact radial cutoff proof therefore applies, including at
the intersections of the faces. The only nonzero normal
components are
$$
\begin{aligned}
 P_x|_{x=0}&=-9t^2v^2y^2 z,\\
 P_v|_{v=0}&=-s t^2 x^2(-41s+8y)(x+y)/6,\\
 P_t|_{t=0}&=-s v^2 x
 [43s v(x+z)+(22s+4v)x^2-18v x z]/6.
\end{aligned}
$$
With $I_x,I_v,I_t$ denoting the face integrals against
$1/(G^3Q\sqrt{YZ})$ after removing the factors $-9,-1/6,-1/6$,
the outward sign gives $J=3I_x+(I_v+I_t)/18$.

## Half-integer summands

Set $k=n+3/2$, $c_n=(n+1)(n+2)/2$, $n=0,1,\ldots$,
and put
$$
 H_k=\sum_{j\ge1}(j^{-1}-(j+k)^{-1}),\quad
 T_k=\sum_{j\ge0}(j+k)^{-2},\quad D_k=H_k/k.
$$
Write $I_i=\sum_n c_n f_i(k)$. The $x$ face is exactly the
[previous integral](swap.md#3-integrating-the-three-faces).
On $v=0$ the same substitution $s=b/(1-u),\ t=b/u$ with
$Q=1$ gives the numerator $x^2[-41b+8(1-x)(1-u)]$
over $(x+b+z-x^2)^3\sqrt{x+b+z}$ in $dx\,db\,du\,dz$.
Thus the previous two beta coefficients $22,-23$ become $4,-41$.
Explicitly
$$
\begin{aligned}
 f_x(k)&=\frac1{k(k+1)}
  \left(\frac{T_k}{k(k+1)}-\frac1{2k^2}+\frac1{2(k+1)^2}\right),\\
 f_v(k)&=\frac{4}{k^2(k+1)^2}-\frac{41}{(k+1)^2(k-1)k}.
\end{aligned}
$$
For $t=0$ take $Q=1$, $W=v/u$, $z=x(1-\eta)/\eta$,
$C=1-uv$. This gives
$$
 \frac{v(1-u)\sqrt\eta\,[43(1-u)v+x(22\eta-18u)]}
 {\sqrt{x C}(C-x\eta)^3}\,du\,dv\,dx\,d\eta
$$
for unit variables $u,v,\eta$ and $0<x<1-v$.
Expand the last cubic denominator and integrate $x,\eta$.
Changing $v$ to $p=(1-v)/(1-uv)$ gives
$$
 f_t(k)=\int_{(0,1)^2}\frac{1-p}{1-pu}
 \left[\frac{43(1-p)p^{k-1}}{(k-1)k}
       +p^k\left(\frac{22}{k(k+1)}-\frac{18u}{k^2}\right)\right]
 \,dp\,du.
$$
Using $\int_0^1 -p^{k-1}\log(1-p)\,dp=D_k$ gives
$$
 f_t(k)=\frac{43(D_{k-1}-2D_k+D_{k+1})}{(k-1)k}
 +\frac{22(D_k-D_{k+1})}{k(k+1)}
 -\frac{18}{k^2}\left(D_{k-1}-D_k-\frac1{k(k+1)}\right).
$$
Each of the three unsigned integrands has a finite sum. The terms
containing $p^k$ use $\int_0^1(1-p)p^k dp=1/((k+1)(k+2))$ with
the inner logarithm from the $u$ integration. This adds at most
a factor bounded by a constant times $1+\log(k+1)$, by the same
$D_k$ identity. The term with an extra $(1-p)$ has still faster
decay. This justifies splitting signs in the last numerator.

For $H=H_k$, $T=T_k$ put
$$
 B_k=\frac{43(H-1)}{48(k-1)^2}-\frac{65H+61}{288(k-1)}
 -\frac{41H-216T+796}{288k}-\frac{44H+108T+121}{96k^2}
 +\frac{9}{16k^3}.
$$
Using $H_{k+1}=H_k+1/(k+1)$ and $T_{k+1}=T_k-1/k^2$ gives
$$
 c_n\left[3 f_x(k)+\frac{f_v(k)+f_t(k)}{18}\right]
 =B_k-B_{k+1}+
 \frac{46H+72T+189}{96k^2}-\frac{H+3}{8k^3}.
$$
The primitive tends to zero. Extending the last two terms to
$k=1/2$ leaves endpoint $-3\pi^2/2-259/48-23l/6$ since
$H_{1/2}=2-2l$ and $T_{1/2}=\pi^2/2$.
The [two earlier sums](swap.md#4-the-final-sum) give
$\sum H_k/k^2=7\zeta(3)/2$ and $\sum T_k/k^2=5\pi^4/24$
over the positive half-integers. Consequently
$$
 J=\frac{5\pi^4}{32}-\frac{33\pi^2}{64}
 -\frac{91\zeta(3)}{96}-\frac{23l}6-\frac{259}{48}
 -\frac18\sum_{k=1/2,3/2,\ldots}\frac{H_k}{k^3}.            \tag{2}
$$

## The last harmonic sum

Write $\operatorname{Li}_j(x)=\sum_{a\ge1}x^a/a^j$ and
$E=\sum_{a\ge1}(-1)^{a-1}H_a/a^3$. Use the integral
$H_k=\int_0^1(1-x^k)\,dx/(1-x)$, set $x=y^2$, sum the
odd powers and integrate by parts. This gives
$$
 \sum_k H_k/k^3=-4\int_0^1
   \log(1-y^2)(\operatorname{Li}_2(y)-\operatorname{Li}_2(-y))
             \,dy/y=-\pi^4/72+8E .
$$
Indeed writing $a=\zeta(2)$ and $b=-a/2$, the two equal-sign
products contribute $2(a^2-b^2)$. The two cross integrals before
multiplication by their coefficients sum to $-ab$ by the derivative
of the product of dilogarithms. The one with $\log(1+y)$ and
$\operatorname{Li}_2(y)$ equals $a^2/2-E$ by expansion using
$\int_0^1 y^{m-1}\operatorname{Li}_2(y)dy=a/m-H_m/m^2$.
This proves the second equality.

The Taylor series of $\log^2(1+x)$ now gives
$$
 E=\frac78\zeta(4)-\frac12 I,\qquad
 I=\int_0^1 \log^2(1+x)(-\log x)\,dx/x.
$$
The preceding series manipulations are absolutely integrable by
comparison with $\sum (1+\log m)/m^2$. Put $y=1/(1+x)$. Then
$$
 I=\int_{1/2}^1 \log^2 y\,(\log y-\log(1-y))
          \left(\frac1y+\frac1{1-y}\right)dy .
$$
Let $C,D$ be the integrals on this same interval of
$\log^2 y\log(1-y)$ divided by $y,1-y$ respectively.
Integrating the cubic logarithm against $1/(1-y)$ by parts gives
$I=3l^4/4+2C-D$. Expansion of $\log(1-y)$ gives
$$
 C=-2\zeta(4)+l^2L_2+2lL_3+2L_4 .
$$
For $D$, the integral of $\log^2 y\log(1-y)/(1-y)$ on the
full interval $(0,1)$ is $-\zeta(4)/2$. Indeed expansion after
reflection yields $-2\sum_{m>j>0}1/(m^3j)$. The sum is
$\zeta(4)/4$ by comparing the product of the two series for
$\zeta(2)$ with the product of their ordered integrals. More
explicitly $\zeta(2)$ has the two successive letters
$dt/t,dt/(1-t)$ with the larger variable first. Of the six
interleavings, four give letters $0,0,1,1$ and two give
$0,1,0,1$, where zero denotes $dt/t$. Expanding the two unit-pole
factors and integrating gives the sums of $m^{-3}j^{-1}$ and
$m^{-2}j^{-2}$ over $m>j$, respectively. Multiplying the series
directly gives twice the latter sum plus $\zeta(4)$.
Finally integrate the derivative of $\log^2 y\log^2(1-y)$
on the upper half and reflect the complementary integral, obtaining
$D=(l^4-\zeta(4))/4$. Substitution gives
$$
 E=\frac{11}4\zeta(4)-\frac14 l^4-l^2L_2-2lL_3-2L_4,
$$
which proves (1) by (2).

## Reproduction

[Exact check](adjacent.py) · [Receipt](adjacent.json)

~~~sh
python3 -B adjacent.py | cmp - adjacent.json
~~~

In addition to the polynomial identities the replay encloses each
result to fix the floor after multiplication by $10^{42}$. It uses
$\pi=16\arctan(1/5)-4\arctan(1/239)$ with the next-term bound
and $180$ terms for the half-argument series. For $3\zeta(3)/4$
it uses the same number of terms of
$$
 \sum_{j\ge0}2^{-j-1}\sum_{i=0}^j(-1)^i\binom ji/(i+1)^3 .
$$
The inner sum integrates $(1-xyz)^j$ on the unit cube, so it
is between zero and one. Summing the geometric series there
gives $1/(1+xyz)$, whose integral is the alternating cubic sum.

The [independent affine divergence and Euler sums](../../../../../notes/reviews/2026-12-13-adjacent.md)
reproduce the three integer floors by a second calculation.
