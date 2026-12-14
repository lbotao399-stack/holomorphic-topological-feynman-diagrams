# Independent check of the six-label star estimates

The [star bounds](../../explore/five-d-cs-costello/order-six/planar/triangle/star_bounds.md)
pass with the corrected variable-length parity test and prices.
I obtain the stronger signed upper bounds
$$
 H_3<1465334/10^6,\qquad H_5<32422/10^6.
$$
These control the full odd multiplicity sums on the indicated supports
in the normalization of $\mathbb E C_6$.

## Signs and packing

The count with one offset selects either all six labels or the
four star labels alone. This follows from the
[active-edge dimension argument](../../explore/five-d-cs-costello/order-six/planar/triangle/offsets.md#passage-to-zero-offsets).
On the active block delete the tight center row. The other rows
have codimension one in the dual of the edge space and annihilate
the radial vector of the positive root. The sign change from
replacing the deleted row by any other row is therefore the sign
of the ratio of their evaluations on the radial vector. The tight
row evaluates to the positive offset after clearing a positive
factor. The row $dm_0$ evaluates to total center length and every
$dt_{0j}$ in the test evaluates to a positive active length.
The insertion determinant is unchanged by these replacements.
With $m_0=1$ and common other offsets $\epsilon>0$ the same
labelled disk has at most one regular root. A putative inactive
pair in a face has prescribed lengths after rescaling by
$\epsilon$, and the active equations form the second diagonal
block. The limiting positive root persists for all small
$\epsilon$. In particular the affine-line proof for paired flips
applies even for distinct limits of the active set.

In the row order used in the
[matching audit](2026-12-13-matching.md), grouping the six
triples cancels the Hermite minus sign. The scalar center row
$dt_{0j}$ replaces its local minor by the alternating sum of
the three indicators for $j$, weighted with the two-coordinate
minors about the center. This forces the center to be a root.
Every other active label must have an active predecessor at the
leading order, since the denominator already uses one power of
$\epsilon$ for each inactive label. Cycle reversal is unchanged.
The separating triangle exclusion is also valid. A nonempty
strict interior of active labels excluding the center would have
a common null direction on its own $3u$ columns in its $3u$
equations.

The [replay](2026-12-13-star-bounds.py) uses the source forest
lists and the independently constructed point-order and price
tables of the [ternary audit](2026-12-13-ternary.md).
Its [sign test](2026-12-13-star-bounds.cpp) multiplies each
unknown orientation individually before packing via erased-edge
incidences. If a shortened test has $q$ remaining triples of
which $u$ are positive, the sign multiplier is $(-1)^{q-u}$.
There are $561,9123,264$ such rows of lengths $1,3,5$ respectively.
The [receipt](2026-12-13-star-bounds.json) gives

| Leaves | Layouts | Labelled | Sum of packed counts | Largest count | Maximum sum of squares |
|---|---|---|---|---|---|
| 3 | 1905 | 74649 | 9483157 | 104 | 30459 |
| 5 | 36 | 1702 | 281868 | 5 | 75 |

The maximum price gap over $55239$ canonical masks is $516$.
The bound on the three-leaf mean square sum is
$$
 \frac3{100}
 \left(-\frac{358976843}{360}+\frac{2699271747}{175}
 -\frac{502255792}{35}+\frac{516}{6}\right)
 =\frac{972374759}{420000}.
$$

## Extra corner estimate

The star summation uses
$(r+2n-2)!!/(r-2)!!=2^n(r/2)_n$, so the multinomial
coefficient and the common scalar factor in the
integral are as stated. For the second moment, Cauchy–Schwarz
against $\prod_i\sqrt{1-p_i}\,dp_i/(2\sqrt{p_i})$ gives
$(\pi/4)^{2r}$ after changing each leaf to $X_i$, because
its area Jacobian cancels $(1-p_i)^{-2}$. Thus the remaining
bound on $\mathbb E B_r^2$ is
$$
 \frac{((r-2)!!)^2\pi^{r-1}}{2^{3r-1}r^r}\,\mathbb E g^r.
$$

Use the same lower and upper coordinate means $L_i,U_i$ as in
the star calculation. After imposing all lower bounds at $t$,
translate the simplex by $tL$. Its size is $R=1-t\sum_iL_i$.
Violation of upper bound $i$ cuts off a triangle of width
$$
 A_i=R-c_i=t(U_i-L_j-L_k),\qquad
 c_i=1-t(U_i+L_i)\ge1-t.
$$
The area fraction of the intersection of two such corners is
$(A_i-c_j)_+^2$, bounded by $(2-1/t)_+^2A_i^2$ since $A_i\le t$.
Summing over ordered pairs and dividing by two bounds the total
overlap by $(2-1/t)_+^2\sum_i A_i^2$. For $t\le3/4$ this improves
upon half the sum. Elsewhere retain the half bound. Thus if $a,e,d$
are the means from the source, and
$u=\mathbb E L_i^2=(r^2/((r+1)(r+2)))^r$, then
$$
 \begin{aligned}
 \mathbb E g^r
 &\le1-\frac{6r}{r+1}a+
 \frac{3r}{r+2}(d-e/2+2e^2)
 -G_r(3e-12e^2+6u+6d),\\
 G_r&=r\int_0^{3/4}t^{r+1}\left(\frac12-(2-1/t)_+^2\right)\,dt .
 \end{aligned}
$$
The last parenthesis in the first line is
$\mathbb E\sum_i(U_i-L_j-L_k)^2$. Since
$0<G_r<r/(2(r+2))$, the net coefficient of $d$ is positive.
Truncating the binomial expansion in $d$ through index 1024
bounds it above. Use 31 terms in each alternating arctangent at
$1/2,1/3$ for an upper bound on $\pi/4$ and the earlier
[pair estimate](2026-12-13-matching.py) for $J$. The exact
integer ceilings obtained for $10^{12}(J,\mathbb E B_3^2,
\mathbb E B_5^2)$ using these upper bounds are
$(61385440522,251809260,2335908)$. Substitution in the two
Cauchy–Schwarz estimates over supports gives the claimed bounds.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-star-bounds.py | cmp - 2026-12-13-star-bounds.json
~~~
