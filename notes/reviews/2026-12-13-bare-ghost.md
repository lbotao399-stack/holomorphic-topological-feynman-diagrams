# Direct signed check of the four-hit zero-jet rows

The [wave data and total derivative argument](../../explore/taxonomy/10d-order-four/lower/bare/README.md)
give the stated three values and determinant. I checked the labelled
terms before their final sum, retaining both orders on the exceptional
leaf and using the planar dual wheel in the scalar step.

An off-ring component lies on one face, with all its external labels
in one consecutive block. It needs an input to avoid a bridge to the
rest of the graph. A deepest off-ring vertex has two external slots
and cannot carry two inputs. Thus it uses the only output on the input
face. A second branch is impossible, and any parent still off the ring
would have an input giving a triangle through the insertion. In a
branch-free ring the four successive input distances are at least four.
In the leaf case the two distances to the attachment are at least
three. There is a unique start, the long gap in the first case and the
attachment in the second. Labels on the length-twelve face fix the
orientation. The four matrix units and the closing unit force the
remaining face in the claimed order.

I enumerated the other three sites by subsets of the ring. For each
proper deletion of chains I used the dimension of the surviving cycle
space, requiring the sum of surviving lengths to exceed five times
this dimension whenever it is positive. This gives 156 direct and
168 leaf terms before identifying the leaf orders. For a wave I tested
each group of like labels on the four cycle columns and repeated the
subset test in dimension three upon removing the saturated groups.
The resulting five shapes on each row agree, with each leaf appearing
twice.

Each orientation is checked by tracing cyclic successors of individual
flags across the internal pairs. Deleting the seventeen heads before
their tails contributes a minus relative to the tail-head convention,
equal to the normal sign here. Moving the four inputs past the thirteen
outputs is even and the left derivatives give another even permutation.
Both leaf orders hence agree term by term. In shape order the signs
with multiplicities are

| Wave | Direct | Leaf |
|---|---|---|
| 1 and 2 | $-1,+1,-1$ | $-2,-2$ |
| 3 | $+1,-1,+1$ | $+2,+2$ |

These signs multiply the **original** signed determinant. A change
to the reduced determinant can also change its sign. I used the
[36-row linearization](2026-12-13-three-ghost.md), preserving all
21 original edge columns. Two grounded inverse checks per term agree.
After the Dirichlet integrals the three power supports have sizes
1179, 72 and 1018.

## Dual scalar summation

Reciprocating all eight resistances changes the graph to its planar
dual by complementary trees. With original powers $p_i$ on spokes
and $r_i$ on rims, the new powers are $9-r_i$ on spokes and
$9-p_{i+1}$ on rims. There is no numerical multiplier. Use these new
powers for the [radial indices](../../explore/circuit-general/cores/wheel.py)
and combine equal histograms, including reflection.

For a histogram of multiplicities $m_i$, put $H(z)=\prod_i(z-i)^{-m_i}$
and $r=\sum_i m_i>9$. At integral angular mode $s\ge8$ evaluate
$$
 \frac{2s^2}{16!}\prod_{j=1}^7(s^2-j^2)
 \sum_{a:m_a>0}\operatorname{Res}_{z=a}
   \frac{H(z)\,dz}{\prod_i(s-z+i)^{m_i}} .
$$
This is the radial summand before expanding either factor in partial
fractions. I computed it from logarithmic derivatives at each distinct
node. The pole order at $a-b$ before the multiplicity polynomial is at
most $m_a+m_b-1\le7$. The polynomial cancels at least one order at
every allowed difference and two at zero. At infinity the first
$r-1$ powers from expanding the second factor have zero total residue,
since $H$ times any polynomial of degree at most $r-2$ has zero
residue at infinity. Thus the displayed function decays at least
as $s^{17-2r}$.

Consequently the common denominator
$s^5\prod_{j=1}^7(s^2-j^2)^6$ of degree 89 permits exact interpolation
of the aggregate numerator on $8,\ldots,97$, checking degree at most
87. Taylor division at each pole and subtraction of the finite sums
up to $7-(a-b)$ leave only weights $0,3,5$. The three vectors and
their determinant agree exactly, including
$$
 \det=\frac{13918133}{1190225926908721653350400000000000}.
$$

From this directory run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-bare-ghost.py | cmp - 2026-12-13-bare-ghost.json
~~~
