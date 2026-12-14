# Strict bounds for the lower insertion in the sixth-order equation

Use the [marked triangle convention](marked.md), with $S_2$ the
sum of the nine squared normalized areas at four interior vertices.
The **whole** marked lower insertion satisfies
$$
             44415404 < 10^{12}D_4(S_2)<356046738 .
$$
Consequently the [leading rank coefficient](README.md) satisfies
$$
\begin{aligned}
 -114863344&<10^{12}\left(k_6^{\rm top}-D_6(1)/6\right)<-113564879,\\
 -1324288135&<10^{12} k_6^{\rm top}<1095859911 .
\end{aligned}
$$
In particular $-1/755<k_6^{\rm top}<1/912$. The term $D_6(1)$
still has to be integrated to determine this coefficient.

The [affine area estimates](angular_affine.md) and
[all-power chain inequalities](area_powers.md) sharpen the first
interval to $(59366520,254062697)$ in the same units.

## A radial comparison on four changing marks

For each individual mark on [22, 37, 49](terminal_edge.md)
and [47](terminal_central.md), let $J$ denote its signed integral.
We prove
$$
                   \frac1{12}J(1)<J(S_2)<\frac{207}{200}J(1).
                                                        \tag{1}
$$
This already holds after one integration at fixed remaining
coordinates in the charts below. We use that the **same** motion
which can make the density negative also restricts how far the
areas can move. Positive terms in the density separately satisfy
(1) since the nine areas are positive and sum to one.

In both charts, after discarding nonnegative terms and a strictly
positive factor independent of $y$, the remaining density is
$$
     (1-xy)\,H(y)\frac{y^{-1/2}\,dy}{(1+y)^3},\qquad
     H(y)=[(1+ay)(1+by)]^{-3},
     \qquad 0\le x,a,b\le1.                               \tag{2}
$$
Here $x$ denotes the coefficient of $y$ in the subtracted term.
Write $e=a+b$. Each of three interior vertices moves from its
initial position towards the fixed mark by the fraction
$\lambda y/(1+\lambda y)$ with respective rates $\lambda=1,a,b$.
Call the rate-one vertex the anchor. When $e<1$ its displacement
at infinite $y$ is a multiple of an outer-triangle chord by at most
$$
                 d=\min(1,(1-x)/(1-e)).
$$
Use $d=1$ for $e\ge1$.

* On 47 use the [radial comparison](terminal_central.md#radial-comparison),
  now setting $y=g\max_i W_i$ and dividing all $W_i$ by their
  maximum to get the three rates. Here $x=\beta/\max_i W_i$
  is the mean rate with weights $\theta_i$. The mark is the
  weighted average of the initial vertices with the same weights.
  Off the anchor all rates are at most $e$, giving
  $1-x\ge(1-e)(1-\theta_{\rm anchor})$. The polynomial excess
  over $(1-g\beta)X$ is nonnegative.
* On 22 and its copies use (2), (5), (6) of the
  [edge calculation](terminal_edge.md), keeping its $s$ fixed.
  Our $x$ is $sP$. Substituting its $p,q$ in the positions gives
  precisely the three stated motions. The anchor starts at $Y'$,
  the other two at $aY'+(1-a)U'$ and $bY'+(1-b)V'$.
  The mark is $sY+(1-s)B$, where
  $Y=(1-(1-b)\eta)Y'+(1-b)\eta V'$.
  In other words $Y$ is a convex combination of the initial
  positions of the anchor and the rate-$b$ vertex with weights
  $1-\eta,\eta$. Thus the displacement uses a fraction at most
  $1-s(1-\eta)$ of a chord. Since $P=1-\eta(1-b)$, we have
  $1-sP\ge(1-e)(1-s(1-\eta))$ for $e<1$.

### Changes in the nine areas

Pair $y=t^2$ and $y=t^{-2}$ for $0<t<1$. Write $v,w$ for the
respective area vectors, $B=\sum v_i^2,\ A=\sum w_i^2$.
Putting $z=t^2$, the two displacements at rate $\lambda$
differ by the following fraction of the full displacement,
$$
           \frac{\lambda(1-z^2)}{(z+\lambda)(1+z\lambda)} .
$$
For the other two vertices drop $1+z\lambda$ and use concavity
of $\lambda/(z+\lambda)$. Thus the sum of changes in positions,
measured in outer chords, is bounded by
$$
             D_0=d\frac{1-z}{1+z}+(1-z^2)\frac e{z+e/2}.
$$

Move the vertices one at a time. A single change by $\delta$
times a chord changes any signed area by at most $\delta$,
since the determinant of two chords of the unit triangle has
absolute value at most one by multilinearity and the vertex test.
There are at most five incident faces. Their changes sum to
zero by telescoping even if an intermediate face flips. Thus the
sum of the absolute changes is at most $4\delta$, and the
Euclidean length of the change vector is at most $2\delta$.
By the triangle inequality, with $D=\min(1,D_0)$,
$$
          |w_i-v_i|\le D,\qquad \|w-v\|_2\le 2D.
$$
The cap is valid for probability vectors. Also
$$
              |A-B|\le u:=\min(8/9,D(2-D)).
$$
Indeed $w_i^2-v_i^2\le w_i^2-(w_i-D)_+^2\le w_iD(2-D)$,
and interchange the vectors for the reverse inequality.

### Integrating both errors

For the signed mass in (2), replacing $H$ by $H(1)$ when $x<1$
need not give a pointwise lower bound. Instead, in the probability
law proportional to $y^{-1/2}(1+y)^{-3}dy$, the two decreasing
factors $1-xy,H(y)$ have nonnegative covariance. We need the
following more precise comparison in units of $H(1)$:
$$
 \int_0^\infty(1-xy)\frac{H(y)}{H(1)}
            \frac{y^{-1/2}dy}{(1+y)^3}\ge \frac{\pi(3-x)}8.
$$
Indeed the mean of $y$ is $1/3$ by beta integration, the mass
is $3\pi/8$, and convexity gives mean $H\ge H(1/3)\ge H(1)$.

For the lower error pair the integral of $S_2-1/9$ and for
the upper error that of $1-S_2$. These are nonnegative
insertions, so in lower bounds we may replace $H(t^2)/H(1)$ by
one, and discard any positive part on the other side of the pair.
After removing the common measure $2\,dt/(1+z)^3$ the coefficients
bounding the two sides are $p,-q$, where
$$
        p=1-xz,\qquad q=z(x-z)_+
                  \left(\frac{(1+e)z}{z+e}\right)^3.
$$
Indeed $(1+a)(1+b)/(1+a/z)(1+b/z)\le(1+e)z/(z+e)$
by cross multiplication. Also $p\ge q$.
The lower estimate for either error is $-qu$.
For $p>q$ one can improve the first using
$$
 p(B-1/9)-q(A-1/9)
 \ge -\frac{pq}{p-q}\|v-w\|_2^2\ge-\frac{4pqD^2}{p-q}.
$$
Subtract the uniform probability vector from each vector, then
complete the square.

The [rational calculation](radial_ratio.py) uses 60 equal
intervals each in $x$ and $e$ up to one and an extra case
$e\ge1$ using $D=1$. It integrates in 120 equal intervals of
$t$. For each cell use upper endpoints for $x,z$ in $p$,
upper $z$ outside the positive part and lower $z$ inside it in
$q$, and lower $e$ there. Bound $d$ with lower $x$, upper $e$,
and $D_0$ with lower $z$, upper $e$. Use lower $z$ in the
common measure. The second error estimate by completing the
square applies only when the lower bound for $p$ exceeds the
upper bound for $q$. The function $pq/(p-q)$ decreases in $p$
and increases in $q$ there. Summing in $t$ first, dividing by
the lower mass and rounding upwards gives losses less than
$27601267/10^9$ and $34006860/10^9$ respectively. These are
smaller than $1/36$ and $7/200$. This proves (1).

## Sum over all 55 marks

Put $L=1/12,\ U=207/200$. For each part we bound
$J(S_2)-LJ(1)$ from below and $J(S_2)-UJ(1)$ from above.
The 27 [chains](marked_blocks.md) and the four marks in (1)
contribute nonnegatively to the first and nonpositively to the
second. Retain the [three two-corner marks](terminal31.md) exactly.
For the remaining parts use units of $10^{-12}$.

* On each [elementary disk](elementary_four.md) put
  $p=2\cdot6318663+6997018$. The lower correction is
  $(1/9-L)p-779915+1398627L$, and the upper is
  $(1-U)p+(U-1/9)4233749$. These follow by separating the
  negative mark before using the bounds on the positive ones.
* On each [inside mark](inside_three.md) take $g,h$ from the
  first two integer columns of its table of three estimates.
  With the notation of (3) there, $g$ is a lower bound on
  the integral of $A/(1+\gamma/13)$, and $h$ an upper bound
  on the integral of $B$. The corrections are respectively
  $$(8/49-L)g-(103/195-L)h,\qquad
     -(U-4/7)g+(U-8/49)h.$$
  For the first, use the lower and mean upper bounds on the
  insertion $V(m)$ in that proof. For the second, apply its
  inequality (3) to the insertion $U-V(m)$. The mean of
  $V(m)$ tilted by $1/(1+\gamma m)$ is at most $4/7$.
  Indeed, under this tilt the ratio of the second moment of
  $m$ to the first is at most $1/5$, its untilted value,
  by negative covariance in the law weighted by $m$.
  Substitute in the quadratic upper bound for $V(m)$ and
  use Jensen for the mean of the tilting factor.

For one elementary disk and one inside disk (three marks), the
combined lower and upper corrections are
$2335816568/28665$ and $-16992383843/44100$. Take three such
copies. Substitute $D_4(1)=4A_4+D_2(S_2)/40$ and the two
exact periods for each of the three two-corner marks.
Finally use the [sixth-order identity and bound](ternary.md#lower-terms).
All endpoint expressions are affine in $\pi^2$. The
[receipt](radial_ratio.json) uses outward rounding with
alternating bounds on $16\arctan(1/5)-4\arctan(1/239)$.

~~~sh
python3 -B radial_ratio.py | cmp - radial_ratio.json
~~~
