# All 23 reversals survive three simultaneous integrations

Each of the 52 irreducible disks of [the sign table](signs.md)
has exactly three interior vertices with two exterior spokes.
Indeed each boundary edge belongs to one interior face. No
second interior vertex sees both endpoints, since that would
give a separating triangle. No interior vertex sees all three
corners, again by irreducibility at this size.

At each such vertex fix the sum of the two spoke lengths, and
integrate their split fraction from zero to one. This describes
three independent ordinary integrals in the original one-corner
motion. **The classification is unchanged after integrating any
subset of these three fractions.** There are always 14 strictly
positive, 15 strictly negative and 23 sign-changing densities.
This does not settle their full sum.

In fact a fixed sign persists under integration. Conversely the
[exact controls](spoke.json) give two opposite signs on each
of the other 23 disks after integrating all three fractions.
At each remaining length list giving a strict sign of the triple
integral, every partial integral has the same strict sign somewhere
in the remaining fraction cube. This follows by integrating it
to obtain the triple integral. It proves both signs for all
partial integrals as well.

## Exact test

Let $U$ be the grounded determinant and $P$ the
[cleared one-corner polynomial](../planar/triangle/moving_sign.md#polynomial-and-beta-reduction)
of degree 27, so $P=8\pi^3 U^{15/2}$ times the density.
For fixed sums the grounded matrix and hence $U$ are constant.
The three Jacobian factors are the three positive sums,
also constant. Thus it suffices to integrate $P$ itself.

The [fraction rule](core.md#exact-degree-and-integration) applies
directly. Indeed the two spokes have identical grounded incidence
columns and the position matrix is affine in each fraction,
its derivative a single column times the difference of the
two exterior positions. Each fraction differential must occur
in the position wedge. The remaining entries include one
affine motion insertion and eight ordinary derivatives. The
total degree is at most nine. For each one fraction the
corresponding ordinary variations share a six-dimensional
space with its differential, so at most five of these and
the motion can supply that fraction. The separate bound is
six. This proves applicability of the 123 rational nodes
by the 190 exact moment tests.

Use unit lengths for the first setting, then the
[second setting](spoke_inputs.json) in sorted chord order.
Only the sums matter on the three pairs. The two integers in
each receipt row are the integrated $P$ multiplied by
$14175\cdot 8^{27}$. The first is negative and the second
positive except for disk 1095 where the order is reversed.
Indeed the [program](spoke.py) multiplies each node weight by
the common denominator 14175, and each length by eight before
using the original Pfaffian. Every evaluation is integral.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B spoke.py | cmp - spoke.json
~~~
