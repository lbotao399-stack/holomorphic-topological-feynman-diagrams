# Independent check of the signed four-anchor reduction for graph 401

[Signed calculation](../../explore/circuit-general/bulk3-angular/wagner/signed.md) ·
[Verification](2026-12-13-wagner-signed.py) · [Exact receipt](2026-12-13-wagner-signed.json)

The signed result from the original ordered labels is
$$
 \frac{296616679553}{28158856298496000}
 +\frac{1483745671}{162956344320000}\zeta(3)
 +\frac{7901}{2619540000}\zeta(3)^2
 -\frac{2787973}{113164128000}\zeta(5)
 -\frac{23}{79833600}\zeta(7).
$$
Multiplying its value by $2^{180}$ gives a number strictly between
$7462261675001817017882684568538630102342026$ and the next integer,
using the [rational zeta bounds](2026-12-13-path-bare.md).
This also gives floor $48693529449263510$ after multiplication by
$10^{28}$.

## Source and terminal checks

I used the [original fibre and real Euler checks](2026-12-13-wagner-bare.md)
and the [additional calibration](2026-12-13-wagner-cascade.md).
Two resistance charts give 500 evaluations on the original ordered
graph. Both integrated fibres match the 318,226-term scalar source.
I reconstructed the symmetric seven-point array on every terminal
record. Each row sums to sixteen, every individual charge is below
eight, and the minimum margin of all 35 three-point cuts is one.
The lowest paired sum is minus one.

| Terminal type | Records |
|---|---:|
| Product at zero link power | 3,938,597 |
| Positive link with an ordinary vacancy | 2,560,109 |
| Zero direct link between two pairs | 15,298 |
| Squared-distance numerator | 2,586 |
| Total | 6,516,590 |

For product terms I applied the four-anchor permutation to both
visible distance powers, evaluated rational triangles by Gaussian
moments and evaluated the other triangles in the reflected coordinate.
Two exact formal evaluations match the product Laurent polynomial.
For the path terms I reconstructed the powers at infinity on both
sides before ordering the three pins. The permutation is simultaneous,
and a missing leaf has all three charges zero. Every one of 1,867,216
nonzero endpoint pairs agrees in its full rational weight. The stream
checks use the compact ordered data digest, ignoring inter-record line
breaks in the endpoint array.

## Squared-distance numerator

Fix the three remaining pins at $0,e,\infty$ with $|e|=1$. Write
$Y,Z$ for the vertices joined only by $|Y-Z|^2$ in the numerator.
Let $L_0,L_1,L_\infty$ be the moments on the first component weighted
by $|Y|^2,|Y-e|^2,1$ respectively, and use $R$ for the second.
The shifted integral on each side is balanced. Strict pin and
three-point bounds include infinity. These scalar moments also
control first absolute moments by $|Y|\le1+|Y|^2$ and the same
inequality for $Z$. Rotational invariance around the pin axis gives
the first vector moments
$$
 \frac e2(L_0+L_\infty-L_1),\qquad
 \frac e2(R_0+R_\infty-R_1).
$$
Thus the numerator integrates to
$$
 L_0R_\infty+L_\infty R_0
 -\tfrac12(L_0+L_\infty-L_1)(R_0+R_\infty-R_1)
 =\tfrac12\sum_{i,j}(1-2\delta_{ij})L_i R_j .
$$
I used the last expression to accumulate signed pairs and divided
by $\Gamma(8)$ only once. After combining these with the ordinary
two-point products, 19,760 weighted products remain. Their 1,047
distinct scalar factors reduce to 343 cases by relabeling the two
points and three pins. Each was computed by an angular integral
and the real Euler equations. The resulting three direct channels
agree exactly with the wheel-based production values.

## Final integration and scope

The real Euler calculation reconstructs each row from the calibration
equations over the rationals before evaluating it. All negative
Laurent orders vanish separately on the 16,753 product rows
(orders $-4$ through $-1$) and the 32,613 endpoint rows (orders
$-5$ through $-1$). The two finite terms and the direct channels
give the five coefficients above.

The verification uses the scalar source, the terminal stream after
the divergence eliminations and the resulting plane inputs. It does
not regenerate the sparse elimination or each intermediate endpoint
Laplacian. The direct moments, two formal product checks and matching
of every endpoint pair test the interface between these steps.

With the [signed driver](../../explore/circuit-general/bulk3-angular/wagner/signed.py)
outputs together in one directory, run from this review directory.

~~~sh
python3 -B 2026-12-13-wagner-signed.py "$archive" | cmp - 2026-12-13-wagner-signed.json
~~~

If the source is separate, supply its path with
`--scalar "$source/401.scalar.json"`. The calculation streams the
terminal and endpoint files. It uses the same Python dependencies
as the previous four-anchor review.
