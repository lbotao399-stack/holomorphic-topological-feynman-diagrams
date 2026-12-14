# Sharp approach to both ends of the two-vertex zero interval

Use the [normalized same-order moment](../../explore/line-defects/4d-cs-crossing/chambers/pair_density.md)
and write $c_j$ for its unique zero as a function of the cosine,
where $j=(j_1,j_2,j_3,j_4)$ lists the four derivative orders.
Put $J=\sum j_i$, $a_*=\pi/\sqrt3$ and
$c_*=\sin(a_*-\pi/2)$. Then
$$
 \boxed{\begin{aligned}
 \lim_{J\to\infty} J\min_{\sum j_i=J} c_j
     &=\frac4{\pi^2},\\
 \lim_{J\to\infty} \frac{\sqrt J}{\log J}
   \left(c_*-\max_{\sum j_i=J}c_j\right)
     &=\frac{\sqrt{1-c_*^2}}{2a_*}\sqrt{\frac2\pi}.
 \end{aligned}}
 \tag{1}
$$
The same constants hold if all four derivative orders are required
to be even, with the limits along even totals.

## Density and angular rank checks

I checked the transformation directly against the
[original triangle integral](../../explore/line-defects/4d-cs-crossing/chambers/pair.md).
For $L>M$ the rational rectangle has upper corners
$(1-L)/(1-M)$ and $M/L$. The determinant of the current map is
$1-a-b$. On dividing the original measure by this determinant,
the two new variables $x,y$ give $dx\,dy/(1-xy)^2$.
The resulting one-variable integral has weight $\log(R/r)$
between zero and the product of the two upper endpoints, $R$.
Each positive power $r^\nu$ against $dr/r$ therefore integrates
to $R^\nu/\nu^2$. Applying this rule to the angular Taylor
series and to $-r/(1-r)$ gives exactly
$$
      D(R,c)=2\arccos(-c\sqrt R)^2-\pi^2/2-\operatorname{Li}_2(R).
$$
The angular series converges absolutely for each $|c|<1$ and the
second series is summable after integration even at $R=1$.
The threshold increases with $R$. Indeed if
$x=\sqrt{\pi^2/4+\operatorname{Li}_2(R)/2}-\pi/2$, then
$Rx'/x\ge(\pi+x)/(\pi+2x)>3/4$ while
$\tan x/(2x)<3/4$ for $0<x<\pi/4$. This proves the sign
interval after integrating and also verifies the stated argument
by even beta concentrations for all its interior points.

The [replay](2026-12-13-wilson-density.py) works directly with
the angular functions in the older triangle recurrence.
It takes the independent angle $t=\pi-\theta$, treats $t,\pi$
as formal symbols, separates even and odd powers of $\sin\theta$
and reduces their squares to $1-c^2$. For total derivatives
$0,2,4,6,8$ on the first endpoint it reproduces all 20 rational
functions and the two determinants in the [receipt](2026-12-13-wilson-density.json).
The common numerator factor is exactly $c^2$ and the rank at
zero is two. The nonmonic primitive quartic in $4c^2-2$ has an
irreducible reduction. I also checked the log-odds translation,
both boundary terms of the half-square integration by parts,
and the independence by translating $t$ through $2\pi$ then
reflecting $t$. For the latter test translations first give
a polynomial identity with the periodic coefficients fixed,
so the polynomial variable need not also be reflected when
separating the even and odd parts of those coefficients.

## The probability law of the density argument

Set $\alpha_i=j_i+1$. Normalize the two monomials by their
positive beta integrals. Equivalently take four independent
unit-rate gamma variables $G_i$ of integer shapes $\alpha_i$,
each a sum of $\alpha_i$ unit exponential variables. The usual
sum and fraction change of variables gives
$L=G_1/(G_1+G_2)$ and $M=G_3/(G_3+G_4)$. Thus
$$
 U=\log\frac{\alpha_1\alpha_4}{\alpha_2\alpha_3},
 \qquad V=\log\frac{G_1G_4}{G_2G_3}-U,\qquad
 \delta=|U+V|,\qquad R=e^{-\delta}.
$$
The root condition is exactly $\mathbb E D(R,c_j)=0$.
We record uniform estimates used for both limits.

* For $Z=G_i/\alpha_i$, $\mathbb E\sqrt Z\le1$ and
  $\mathbb E Z^{-1/2}\le\sqrt\pi$. The second follows at
  shape one by the gamma integral and at larger shapes by
  convexity applied to the average of exponentials. Thus
  $\mathbb E e^{|V|/2}$ is uniformly bounded.
  Choose a fixed $B$ with $\Pr(|V|\le B)\ge1/2$ uniformly.
  For $h=e^{-|U|}$ one has
  $h e^{-|V|}\le R\le h e^{|V|}$. In particular
  $\mathbb E\sqrt R$ is bounded above and below by positive
  absolute multiples of $\sqrt h$.
* For shape $k\ge3$, $\mathbb E(\log Z)^2$ is bounded by
  an absolute constant divided by $k$. Indeed
  $|\log Z|\le|Z-1|(1+1/Z)$, the variance of $Z$ is $1/k$,
  and $\mathbb E(1-1/Z)^2=1-2k/(k-1)+k^2/((k-1)(k-2))$.
  For $k$ tending to infinity, $\sqrt k\log Z$ tends in law
  to the standard normal by the central limit theorem for
  the exponential sums and the derivative of $\log$ at one.

## Opposite corners

The derivative
$$
 \partial_c D(R,c)=\frac{4\sqrt R\,\arccos(-c\sqrt R)}
                              {\sqrt{1-c^2R}}
$$
is bounded above and below by positive constants times $\sqrt R$
on $0\le c\le c_*$. Put $D(R,0)=-\operatorname{Li}_2(R)$ and
use $\operatorname{Li}_2(R)\ge R$. The mean value theorem
and the preceding event $|V|\le B$ give $c_j\ge C\sqrt h$ for
an absolute $C>0$.

Along any sequence with $Jc_j$ bounded we can therefore suppose,
after complementing one choice of orientation by interchanging
$L,M$ if needed, that $h=\alpha_1\alpha_4/(\alpha_2\alpha_3)$
and $J^2 h$ is bounded. The positive integers $\alpha_1,\alpha_4$
are bounded and both $\alpha_2,\alpha_3$ are bounded below by
positive multiples of $J$. Pass to a subsequence on which
$\alpha_1=k$, $\alpha_4=l$, $\alpha_2/J\to p$ and
$\alpha_3/J\to1-p$ with $0<p<1$.

Conversely, for any such corner sequence,
$J^2R$ converges in law to $G_1G_4/[p(1-p)]$. Its second
moments are bounded because $R\le G_1G_4/(G_2G_3)$ and the
second inverse moments of the large shapes are given above.
Thus first moments and square-root moments converge. Using
$\operatorname{Li}_2(R)/R\to1$ at zero and the uniform bound
$\operatorname{Li}_2(R)/R\le\pi^2/6$, the root equation first
implies $c_j\to0$. Dividing its two sides by the corresponding
powers of $J^{-1}$ and using the derivative formula gives
$$
 \lim Jc_j=
 \frac{1}{2\pi\sqrt{p(1-p)}}
 \frac{\Gamma(k+1)\Gamma(l+1)}
      {\Gamma(k+1/2)\Gamma(l+1/2)}.
$$
Each gamma ratio increases strictly with its integral argument.
The minimum is at $k=l=1$, $p=1/2$. Such words exist by dividing
the total as evenly as possible between the two active orders,
including on the even grid. This proves the first limit by
subsequence compactness.

## The diagonal and its transition layer

Suppose first that $\alpha_i/J\to p_i>0$ and
$\sqrt J\,U\to b$ for some real $b$. Put $\sigma^2=\sum_i 1/p_i$
and let $Z$ now be a standard normal. We obtain the stronger law
$$
 \lim\frac{\sqrt J}{\log J}(c_*-c_j)=
           \frac{\sqrt{1-c_*^2}}{8a_*}\,
                    \mathbb E|b+\sigma Z| .                   \tag{2}
$$
Indeed $\sqrt J\,\delta$ converges in law to $|b+\sigma Z|$
and has bounded second moments. At the limiting cosine set
$g(t)=D(e^{-t},c_*)$. Then
$$
               \lim_{t\downarrow0}\frac{g(t)}{t\log(1/t)}=1
$$
by integrating $-\log(1-e^{-t})$ from zero and using the bounded
derivative of the angular term. The functions
$\sqrt J\,g(y/\sqrt J)/\log J$ converge locally uniformly for
$y\ge0$ to $y/2$ and are bounded by a constant times $1+y$.
This follows from the displayed limit, boundedness of $g$ and
boundedness of $y|\log y|$ on $[0,1]$. The second moment bound
justifies passage through the expectation. Since $R$ tends to
one, monotonicity gives $c_j\to c_*$. The averaged derivative
then tends to $4a_*/\sqrt{1-c_*^2}$, proving (2).

To prove optimality take any sequence with
$\sqrt J(c_*-c_j)/\log J$ bounded. In particular $c_j\to c_*$.
Under the probability measure tilted by $\sqrt R/\mathbb E\sqrt R$,
$R$ tends to one in probability. Indeed $D(R,c_*)/\sqrt R$
is positive away from one and extends at zero with positive
value $2\pi c_*$, and the expectation of this quotient under
the tilted law tends to zero by the derivative bound.
The event $|V|\le B$ has uniformly positive tilted mass by the
bounds for $h$. Hence $U$ must be bounded. On each event
$|V|\le B'$ with fixed $B'$ the tilt is now bounded below.
Taking $B'$ arbitrarily large shows $\delta\to0$ in probability
under the original law too.

All four shapes must tend to infinity. Otherwise some bounded
shape on a subsequence contributes a log gamma variable with
uniformly bounded density. Conditioning on the other three
prevents concentration in an arbitrarily short interval.
It follows that $V\to0$ in probability and $U\to0$.

Let $m$ be the least shape. After passing to a subsequence the
ratios $m/\alpha_i$ have limits and their sum is at least one.
Thus $\sqrt m\,V$ has a nondegenerate normal limit. If
$m/J\to0$, a fixed positive probability has
$\delta\ge1/\sqrt m$ and $\delta$ below any fixed positive
cutoff. To see this, pass to a further subsequence on which
$\sqrt m\,U$ converges or diverges in absolute value, then
use the normal limit. The small-argument bound on $g$ gives
$\mathbb E g(\delta)\ge C'(\log m)/\sqrt m$ with $C'>0$.
This contradicts the assumed bound by the derivative formula,
since $\sqrt{J/m}\log m/\log J$ tends to infinity. For
$m\ge\sqrt J$ use the log ratio directly, and otherwise use
$\sqrt{J/m}>J^{1/4}$. Consequently all proportions are bounded
away from zero.

Finally $\sqrt J\,U$ is bounded. Otherwise along a subsequence
$\delta\sqrt J$ would diverge in probability while $\delta\to0$.
The same lower bound applied on
$C''/\sqrt J\le\delta$ below a small cutoff, with $C''$ arbitrarily
large, again contradicts boundedness. We have proved the
hypotheses of (2) after taking a subsequence. The mean absolute
normal displacement is minimized at $b=0$ by symmetry and strict
increase on the positive half-line. Cauchy's inequality gives
$\sigma\ge4$ with equality at $p_i=1/4$ for every $i$. These
parameters are attained in the limit by balancing all four
orders up to a bounded difference, also with all orders even.
This proves the second limit of (1).

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-wilson-density.py | cmp - 2026-12-13-wilson-density.json
~~~
