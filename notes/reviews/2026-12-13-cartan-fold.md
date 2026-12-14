# Ordered positions and a marked triangle control

This is an internal check of [the consolidation](../../explore/five-d-cs-costello/order-six/cartan/fold.md).
The [script](2026-12-13-cartan-fold.py) takes the signed terms from
that calculation and the common exterior density. It reconstructs
the expanded graph, routing and signed cycle basis using the
[reverse tree check](2026-12-13-cartan-star.py).

For two ordered fractions on an edge, write the larger as $s$ and
the smaller as $st$, leaving the third fraction $w$ unchanged.
The measure is $s\,ds\,dt\,dw$ on the unit cube. In particular
the monomial of powers $(i,j,k)$ integrates to
$$
\frac{1}{(i+j+2)(j+1)(k+1)} .
$$
The individual bounds $i,j,k\le6$ and total bound $i+j+k\le9$
therefore require degrees $9,6,6$ for the three respective
measures. The script checks all 190 moments of the rational rule.
It then uses six nodes for $s\,ds$ and four for each other measure
modulo $1000000007$, certifying the univariate moments first.
Unordered placements use four nodes in each variable. These
$64,96,96$ node rules on the $389,57,99$ placements recover the
full stream hash and give total rank 33 after addition to the
previous 598 contributions. This counts functions on separate
domains before the length integrations.

## Equal exterior arms

The single square root on the marked edge also admits an explicit
independent control. Set the three exterior arms to one and omit
the exterior factor $\pi$. Write
$$
D=(x+1)(y+1)+(y+1)(z+1)+(z+1)(x+1),\qquad
I=\int_{(0,\infty)^3}\frac{x^{11/2}\,dx\,dy\,dz}{D^{15/2}}.
$$
Use $t=\sqrt{y+z+2}$, $Z=z+1$. The integral over $x$ is
$\frac{2}{13}t^{-13}[(1+Z)t^2-Z^2]^{-1}$ by the beta integral.
The two roots in $Z$ are
$Z_\pm=(t^2\pm t\sqrt{t^2+4})/2$.
The limits $1,t^2-1$ are symmetric about $t^2/2$. Including
the Jacobian $2t$ gives
$$
I=\frac8{13}\int_{\sqrt2}^\infty
\log\frac{Z_+-1}{1-Z_-}\,\frac{t^{-13}\,dt}{\sqrt{t^2+4}}.
$$
Set $1/t=(w-w^{-1})/4$, $W=\sqrt3+\sqrt2$,
$r=3-2\sqrt2$ and $u=(w-1)/(w+1)$. Then
$Z_-=u^2-1$, $Z_+=u^{-2}-1$. For
$L(z)=\log((1+z)/(1-z))$ the real logarithm becomes
$$
H(w)=\log\frac{1-2u^2}{u^2(2-u^2)}
=2L(1/w)-L(r/w)-L(rw).
$$
Consequently $54525952 I=\int_1^W H(w)(w-w^{-1})^{12}\,dw/w$.
The algebraic factor splits as $924/w+G'(w)$ for
$$
G(w)=\sum_{j=1}^6\frac{(-1)^j}{2j}\binom{12}{6+j}
(w^{2j}-w^{-2j}).
$$
The boundary term $GH$ vanishes at both ends since $H(W)=0$ and
$G(1)=0$ with only logarithmic growth of $H$ there. Put
$a=(429590474,12642506,373256,10744,346,10)$ indexed from zero.
The script checks the rational identity
$$
-GH'=-\frac1{15}\sum_{j=0}^5 a_j(w^{2j}+w^{-2j-2})
+\frac{295068984\sqrt2}5\frac{d}{dw}
\log\frac{(w+1/r)(w-r)}{(w+r)(1/r-w)}.
$$
The logarithm argument is one at the lower endpoint and three
at the upper. With $\Lambda(z)=\operatorname{Li}_2(z)-
\operatorname{Li}_2(-z)$ one has $\Lambda'(z)=L(z)/z$ and
$\Lambda(1)=\pi^2/4$. Combining the terms yields
$$
\begin{aligned}
54525952 I={}&924\left(\frac{\pi^2}2-2\Lambda(1/W)
              +\Lambda(r/W)-\Lambda(rW)\right)\\
&+\frac{295068984\sqrt2}5\log3
 -\frac{3369685924784\sqrt2}{51975}.
\end{aligned}
$$
The [receipt](2026-12-13-cartan-fold.json) includes the unique
integer $\lfloor10^{70}I\rfloor$ from a 512-bit ball evaluation.

From the repository root run

~~~sh
python3 -B explore/five-d-cs-costello/order-six/cartan/star.py --rows /tmp/star.jsonl >/dev/null
python3 -B notes/reviews/2026-12-13-cartan-fold.py /tmp/star.jsonl | cmp - notes/reviews/2026-12-13-cartan-fold.json
~~~
