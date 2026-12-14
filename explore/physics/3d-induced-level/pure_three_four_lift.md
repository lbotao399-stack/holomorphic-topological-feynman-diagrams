# The ghost classes through the fourth differential

Continue [the fourth-order tests](pure_three_four.md) at
$a\ge8$, writing $n=J-a$ as there. The contribution from the
one-ghost subspace to $E_5^{3,a}$ has series exactly
$$
 \frac{t^5}{1-t}.
$$
Thus outside $b=\pm2,\pm1/2$ this is already the whole series.
At these four ratios the previous possible additional
$t^6/(1-t)$ belongs to the quotient by the one-ghost subspace.

## Reducing the test to two finite systems

Use the equations
$$
 D Y=Q_2 X,\qquad Q_2 Y+D Z=Q_4 X
 \tag{1}
$$
on the double poles, where $D$ is the classical operator and
$Q_2,Q_4$ use rational units. Here $X$ is a sum of one-ghost
generators and total derivatives. The candidate with $n=5$ is
$A_0c_3$. At $n=6$ take $A_0c_4,A_1c_3$, with $A_i$ as in
[the elementary pole basis](pure_bound.md#the-double-pole-kernel).
All three reached $E_3$. The [previous one-ghost
test](pure_three_four.md#a-one-ghost-test) shows that an order-four
survivor is determined by its index-three coordinates. In fact at
each higher undifferentiated weight all available indices are at
least four, so its coordinates vanish there. This test separates
the overall derivatives.

For the two remaining weights use precisely the
[source and primitive lists](pure_three_rank.md) at weights
$n+2,n+4$, now for $Y,Z$ respectively. We justify sufficiency
for the inhomogeneous equations (1).

* The right side of the first equation has at least one ghost.
  Thus the partner part of $Y$ is a $\delta$-cycle, and the
  ghost-free part of the second equation forces its curl to be
  independent of the marked variable by [the double-curl
  test](pure_three_four.md#two-partner-slots). As in the source
  list, use only partner index one on simple poles, with overall
  derivatives allowed. Changing $Y$ by a $D$-boundary can be
  absorbed into $Z$ by anticommutation.
* The one-ghost term of $Q_2X$ has only simple poles with partner
  index one. Thus the gauge equation for the partner part of $Y$
  has this additional prescribed term. It separates by derivative
  order in the curl basis. The same $B_2$ and extra-pole
  primitives as in the source list remove the resulting zero
  curl. The two-ghost terms of $Q_2X$ have no positive $B$
  positions. Consequently the remaining $\delta$-closed two-ghost
  residual again has only simple poles and no positive $B$
  positions, before overall differentiation. It is removable
  separately at each derivative order by the bilinear gauge
  complex. All further freedom in $Y$ is a classical cycle.
  Among these, the partner part is still restricted by its curl
  and the remaining ghost classes lie in the same list.
* In the second equation the additional $Q_4X$ term has a
  one-ghost part with only simple poles, no positive $B$ slots,
  and partner index two. Its two-ghost part has no positive $B$
  slots. The [primitive reduction](pure_three_rank.md#a-sufficient-list-of-primitives)
  therefore applies without enlarging the list for $Z$.
  Its two successive obstruction tests again separate by
  overall derivative order, also on combinations with homogeneous
  solutions added to $Y$. This proves that exact solvability
  can be tested at the indicated undifferentiated weights.

## Ranks

In the [earlier rank calculation](pure_three_rank.py), append
$(Q_2X,Q_4X)$ as columns to the matrix for
$(DY,Q_2Y+DZ)$. Use ordinary powers with $a=8$ since changing
to divided powers makes the entries independent of $a$. For
$X$ the direct fourth action is particularly short. It has
eight undifferentiated $B$ letters, two positive scalar jets
on simple poles and a ghost. In the [fourth-order
conventions](special_fourth.md#operators-on-the-required-cells)
the following are the only contributions.

* A cycle inserts $c_4$ with coefficient $(1+b^5)/630$ per
  ordered four positions.
* A five-$B$ path inserts $\psi_{i,2}\phi_{i,2}$ with
  coefficient $-q_i^5/180$ per ordered five positions.
* A path with left scalar endpoint of order $d$ and four
  $B$ positions inserts $c_j\phi_{i,r}$. Multiply by $q_i^5$
  and the corresponding moment of spoke orders $(d,0,0,0,0)$.
  Take the derivative on the positive scalar jet and separately
  on its pole, the latter with order zero and multiplicity $-1$.

The new ghost precedes the spectator. With both matrices
evaluated over the given charge ratio the ranks are

| $n$ | $b$ | before adjoining | after adjoining |
|---|---|---:|---:|
| 5 | all allowed | 394 | 394 |
| 6 | $-2,-1/2$ | 618 | 620 |
| 6 | all other allowed | 619 | 621 |

The [replay](pure_three_four_lift.py) uses the same polynomial
elimination as the earlier calculation, with extra columns
included when recording bad pivots. The
[receipt](pure_three_four_lift.json) gives both pivot orders'
common reciprocal factors. Besides excluded or nonreal roots,
only $b=-2,-1/2$ and at $n=5$ the roots of $b^2+4b+1$
need checking. Direct arithmetic in the indicated fields and
species exchange verify those ranks.

Thus $A_0c_3$ lifts and the two generators at $n=6$ have
independent obstructions. No incoming fourth differential is
possible from degree two at these counts. This proves the
series, including all total derivatives.

~~~sh
python3 -B pure_three_four_lift.py | cmp - pure_three_four_lift.json
~~~
