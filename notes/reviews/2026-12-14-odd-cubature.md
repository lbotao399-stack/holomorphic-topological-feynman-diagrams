# Angular values from interval determinants

[Angular table](../../explore/twisted-holography-N4/symmetry/ends.json) · [Independent endpoint proof](2026-12-14-odd-ends.md) · [Cubature replay](2026-12-14-odd-cubature.py) · [Results](2026-12-14-odd-cubature.json)

I checked all fourteen pairs directly, with one assignment of
the two marked ends. The calculation uses unit-axis exterior
factors and integrates polynomial moments of the six resistances.
It does not need inverse momentum matrices.

## Reduction on the open chain

Number the vertices from zero to six with the five waves in an
arbitrary order at the interior vertices. For one spatial
coordinate, call an interior vertex fixed when the external
factor extracts that odd variable. Call an endpoint fixed
when its variable is absent from the requested end monomial.
Delete the fixed columns of the difference matrix for this
coordinate. A coordinate with no fixed vertex leaves a
translation kernel, hence gives zero.

Otherwise the signed sums on the intervals between consecutive
fixed vertices span all the remaining row relations. There
are exactly six intervals over all coordinates, since the
number of fixed vertices is
$(1+a+b)+(10-a-b)=11$ and there are five coordinates.
For an interval from $u$ to $v$ in coordinate $i$, the
remaining six entries are
$$
       \left(\mathbf1_{u\le e<v}\,y_e^i\right)_{e=0}^{5}.
$$
Here $y_e$ is the current with $y_e-y_{e-1}=p_e$ and zero
time-weighted mean. I fixed the orientation from the raw
determinant. Put the auxiliary variable of each interval at
its starting edge and nowhere else, giving the identity on
these six relations. With endpoint columns in the specified
order and interior insertions in the original field order,
this gives the sign of the quotient determinant. The sign
was checked for every ordering. The additional heat factor
is minus the ordered momentum determinant.

Use normal momentum conservation to put the flux momentum
equal to minus the sum of the other normal momenta minus
the third normal covector. This incorporates the residue
pairing with $\exp(w_3)$. If a tangent wave lacks its
complementary tangent flag, take the difference of normal
exponents one and zero on that wave. All occupied flags
annihilate the resulting momentum. Constant terms subtracted
from normal scalar waves give momenta zero and vanish by
the heat factor. This also verifies the stated degree and
divergence conditions on the test family.

## Exact integration

The heat determinant is constant in the times. Each of the
six remaining rows is linear, so degree six suffices. I used
a degree-seven rule on the five-simplex. For
$i=0,1,2,3$ take the compositions $\beta$ of $3-i$ into
six nonnegative parts. Each point
$(2\beta+1)/(12-2i)$ has weight
$$
       \frac{(-1)^i(12-2i)^7}{64\,i!\,(12-i)!}.
$$
The 84 nodes reproduce each of the 792 homogeneous degree-seven
moments $\prod_j k_j!/12!$ directly. Multiplying by the sum
of the times covers every smaller degree. Applying this rule
to 372,960 integer determinants after clearing row denominators
gave 1,607 nonzero ordered contributions before collecting the
normal exponent differences. With the half factor for the
specified endpoint assignment, the results are

| End degrees | Value | End degrees | Value |
|---|---:|---|---:|
| 0,1 | $1/24$ | 1,4 | $1/960$ |
| 0,2 | $-1/72$ | 2,2 | $-29/20160$ |
| 0,3 | $-1/360$ | 2,3 | $13/20160$ |
| 0,4 | $109/40320$ | 2,4 | $1/1440$ |
| 1,1 | $1/36$ | 3,3 | $-1/720$ |
| 1,2 | $1/480$ | 3,4 | $11/20160$ |
| 1,3 | $11/4032$ | 4,4 | $1/1728$ |

Run `python3 -B 2026-12-14-odd-cubature.py | cmp - 2026-12-14-odd-cubature.json`
in this directory.
