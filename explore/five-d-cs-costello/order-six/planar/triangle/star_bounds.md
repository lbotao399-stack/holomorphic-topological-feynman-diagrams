# Summing all multiplicities at a star

In the [Hermite sum](hermite.md) for $\mathbb E C_6$ let $H_3$ collect
all 60 labelled supports consisting of a three-leaf star and one
disjoint pair. Let $H_5$ collect the six five-leaf stars. Every edge
can have any positive odd multiplicity. The following are one-sided
bounds with the overall Hermite sign included.
$$
 H_3<3/2,\qquad H_5<1/30.
$$
These supports are disjoint from [the perfect matchings](matching.md).
Other supports remain open.

## Removing the center thresholds

Write $0$ for the star center in the proof, $i=1,\ldots,r$ for
its leaves, $r=3$ or $5$. Fix generic positions and every directed
threshold $p_{ij}$ **except** the thresholds from the center.
Take the [single offset](offsets.md#invariance-and-splitting)
$D^0=e_0$. In the limit all vertices are active, or the star alone
is active and the pair is inserted in a triangular face of the active
disk. All active edges have positive limiting weights. Write
$m_i=\sum_a t_{ia}$ including the exterior neighbors.

In the active disk replace the center equation by $m_0=1$. Every
other active threshold row is linear homogeneous, using the unique
neighbor in the support. The harmonic means are homogeneous too.
At a regular root these rows have exactly the radial kernel, and
the old center row, evaluated on that radial vector, gives $1$.
Thus any linear gauge positive on the active root preserves the
determinant sign. The active weights in the new gauge are
independent of the omitted thresholds. The omitted conditions are
exactly
$$
              p_{0i}<P_i=t_{0i}/m_0\qquad(1\le i\le r).
$$
Indeed divide the normalized weights by
$\min_i(t_{0i}/p_{0i}-m_0)$ to recover the root. Ties or equality
at the upper bounds have measure zero. The inserted pair, when
present, satisfies the two positive-offset equations in its own
triangle, with a nonsingular linear system independent of the
center thresholds.

For the full labelled disk use the gauge $m_0=1$ and common offset
$\epsilon$ at every other label. Every limiting configuration above
continues to a positive solution for all sufficiently small positive
$\epsilon$. The inserted pair has lengths $\epsilon$ times its
unit-offset lengths and the active system absorbs the resulting
linear perturbation. Its matrix is invertible by block triangularity.
The full system now depends only on the *fixed* thresholds. Thus a
labelled disk permits at most one such configuration, even across
different choices of active labels and center thresholds. Any two
disks contributing positively must pass the [flip packing
test](matching.md#packing-opposite-signs) together, because they
solve the same linear equations on their union at a common
$\epsilon>0$. The common center gauge is important here.

## Necessary signs and counts

Use the [local determinants](matching.md#an-alternating-determinant-and-its-surviving-forests)
with scalar equation first at each vertex. For the center one may
replace $dm_0$ successively by $dt_{0j}$ for every incident **active**
edge, also allowing exterior $j$. At $\epsilon=0$ each choice is
positive on the radial vector of the active block. At a column
triple $a,b,c$ its local determinant is exactly
$$
 \mathbf1_{a=j}[0bc]-\mathbf1_{b=j}[0ac]+\mathbf1_{c=j}[0ab].
$$
This is the self-predecessor term of the forest formula, with mate
$j$ and weight one. The remaining rows use the same alternating
formula and the same cycle reversal as for pairs. Clear only the
noncenter denominators $m_i+\epsilon$. Each inactive vertex then
costs at least one power of $\epsilon$, and the denominator product
has order exactly the number of inactive vertices. The leading
terms have only active predecessors at active vertices and the
only active root is the center. A positive determinant therefore
requires a positive surviving forest for **every** gauge.

Also discard any disk with a separating triangle enclosing active
labels but missing the center in its strict interior. Such a triangle
has active corners, since the inactive pair lies in a single active
face. The $u>0$ strictly interior active vertices use only $3u$
local edge variables in their mean and threshold rows. All $3u$
rows annihilate the nonzero local scale, forcing singularity.

For each support $m$ and order type, let $F_m$ be the number of
remaining labelled disks after taking the union over possible
active sets, identifying duplicates and subtracting disjoint flip
pairs as in [the matching calculation](matching.md#finite-certificate).
It bounds the number with positive sign, uniformly in the fixed
thresholds. The [integer checker](star_bounds.cpp) tests all
55,239 corner orbits with [these prices](star_bounds.txt) in the
rank, area and insertion conventions of [the price certificate](ternary.md#exact-certificate).
The three-leaf check is
$$
 200\sum_m F_m^2-R-6L-6V\le516.
$$
The upper expectations for $R/6,L,V$ are respectively
$-358976843/360,2699271747/175,-502255792/35$.
For the five-leaf supports a maximum suffices. This gives
$$
  \mathbb E\sum_{m\,\text{three-leaf}} F_m^2\le
  972374759/420000,\qquad
  \sum_{m\,\text{five-leaf}} F_m^2\le75.
$$

## Integrating the star

Put $p_i=p_{i0}$, $q_i=2n_i+1$, $n=\sum_i n_i$. The center box
has probability $\prod_i P_i^{q_i/2}$. At fixed leaf thresholds
the positive disks and their normalized weights are independent of
$n_i$. Including the leaf densities and Hermite coefficients, the
sum of nonnegative upper bounds on one disk has star factor
$$
 \begin{aligned}
 &(2/\pi)^{(r+1)/2}\sqrt{\prod_i P_i}\prod_i\frac{dp_i}{2\sqrt{p_i}}
 \sum_{n_1,\ldots,n_r\ge0}(r+2n-2)!!
           \prod_i\frac{(p_i P_i)^{n_i}}{2^{n_i}n_i!}\\
 &= (2/\pi)^{(r+1)/2}(r-2)!!\sqrt{\prod_i V_i}
      \prod_i\frac{dp_i}{2\sqrt{p_i(1-p_i)}},\qquad
 V_i=\frac{(1-p_i)P_i}{1-\sum_j p_j P_j}.
 \end{aligned}
$$
This is the multinomial series of exponent $-r/2$.
Its argument is strictly less than one since $\sum P_i\le1$.

Write $Y$ for the center and $Y_i$ for the leaves in barycentric
coordinates. The leaf and center mean equations give
$$
 X_i=\frac{Y_i-p_iY}{1-p_i}\in\triangle,\qquad
                  \sum_i V_i X_i\le Y
$$
coordinatewise. For coordinate $a$ put
$L_a=(\prod_i X_{i,a})^{1/r}$ and $U_a=(\prod_i(1-X_{i,a}))^{1/r}$.
Apply the arithmetic-geometric mean inequality to each coordinate,
each sum of two coordinates, and the total. Then
$$
 \sqrt{\prod_i V_i}\le r^{-r/2}g^{r/2},\qquad
 g=\min\left(1,\min_a Y_a/L_a,\min_a(1-Y_a)/U_a\right).
$$
Use $g=0$ outside the allowed triangles. Thus the star factor
integrates to at most the common bound $B_r$ obtained by replacing
$\sqrt{\prod V_i}$ by this right hand side, independent of the disk
and of the disjoint pair. The pair, if present, contributes at most
$(2/\pi)\arcsin\sqrt{b_{ij}b_{ji}}$ by the
[matching box calculation](matching.md#averaging-the-target-boxes),
including for an inserted pair since its means still use points
inside the original triangle.

Apply Cauchy–Schwarz to $B_r$ in the measure
$\prod_i\sqrt{1-p_i}\,dp_i/(2\sqrt{p_i})$ of mass $(\pi/4)^r$.
In the square, changing each independent uniform leaf to $X_i$
gives Jacobian $(1-p_i)^2$, cancelling the squared denominator.
Consequently for independent uniform $Y,X_1,\ldots,X_r$,
$$
 \mathbb E B_r^2\le
 \frac{((r-2)!!)^2\pi^{r-1}}{2^{3r-1}r^r}\mathbb E g^r.
$$
Conditional on the $X_i$, the event $g\ge t$ requires
$tL_a\le Y_a\le1-tU_a$. Hölder gives $\sum L_a\le1$,
$\sum U_a\le2$, $U_a\ge L_b+L_c$ and $L_a+U_a\le1$
for distinct $a,b,c$. The lower bounds retain area fraction
$(1-t\sum L_a)^2$. Each upper violation removes a corner of area
fraction $t^2(U_a-L_b-L_c)^2$, and no three violations meet for
$0<t<1$. Subtract at least half their sum. Integrating with
$r t^{r-1}dt$ gives
$$
 \mathbb E g^r\le 1-\frac{6r}{r+1}a+
        \frac{3r}{r+2}(d-e/2+2e^2),
$$
where elementary uniform-triangle integrals yield
$$
 a=\mathbb E L_1=\left(\frac{2r^2}{(r+1)(2r+1)}\right)^r,\quad
 e=\mathbb E U_1^2=\left(\frac r{r+1}\right)^r,\quad
 \mathbb E(U_1 L_2)=e^2,\quad
 d=\mathbb E(L_1 L_2)=\frac e4\left(\int_0^1(1-x^2)^{1/r}dx\right)^r .
$$
Indeed the sum of two coordinates has density $2u$ on $(0,1)$
and their conditional share is uniform. The $\mathbb E L_1^2$
terms cancel. Truncate the last binomial integral after index 512
(all subsequent terms are negative) and use $\pi<355/113$.
The [rational replay](star_bounds.py) bounds $10^{12}\mathbb E B_r^2$
above by $254986024$ and $2361833$ respectively.

Finally use Cauchy–Schwarz on positions and supports. The pair is
independent of the star, with second moment $J<61396825/10^9$.
Therefore
$$
 H_3\le\sqrt{60\cdot(972374759/420000)\,J\,\mathbb E B_3^2}<3/2,
 \qquad
 H_5\le\sqrt{6\cdot75\,\mathbb E B_5^2}<1/30 .
$$
Reproduce the [receipt](star_bounds.json) with the dependencies
used for the matching calculation.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B star_bounds.py | cmp - star_bounds.json
~~~

## A sufficient bound on the remaining signed sum

The [independent moment bounds](../../../../../notes/reviews/2026-12-13-star-bounds.md)
and the [matching calculation](../../../../../notes/reviews/2026-12-13-matching.md)
give the joint strict upper bound
$$
 H+H_3+H_5 < 409/250+732667/500000+16211/500000=783439/250000 .
$$
Write $R$ for the signed sum of every other support. The absolute
summability proved for the [Hermite expansion](hermite.md) permits
this partition. By the [chamber identity](chambers.md),
$$
 46080 k_6^{\rm top}
 < R - \frac{20064067111691}{9653364000000}.
$$
Indeed the two alternating arctangent series for $1/2$ and $1/3$
through degree 25 give $\pi<355/113$ after multiplying their sum
by four. Substituting this rational endpoint into
$402623/4725-130727\pi^2/16128-783439/250000$ gives the subtracted
fraction. Thus $R\le 2$ would suffice for a strictly negative
leading coefficient. The [four-vertex path calculation](paths.md) now bounds the
remaining size-four supports by $5/3$. A bound of $2/5$ on the
signed sum for supports of size at least five would suffice.
