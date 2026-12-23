# Relative degree three

In the [quadratic term](../) take the leading relative symbol at degree three in $k=(p_+-p_-)/2$. Its potential covectors $u,v$ alternate. The total excess of the strict vector orders over one is fifteen. For $h$ vector slots and $r$ nonzero pairings $k(v_i)$ use the [primary filtration](../pairings.md) with $a=3$, $\mu=(1,1)$.

The [primary character](primary.py) uses the [degree-five calculation](../five/#dimensions-on-the-filtration) with $5-r$ replaced by $3-r$, hence distinguished momentum degree $1+r$ in the four-variable calculation. Subtract the three quotient dimensions from the [full five-variable character](../dimensions.py) separately at each profile of vector orders. The [results](primary.log) are

| Subquotient | $h=7$ | $h=8$ | $h=9$ |
|---|---:|---:|---:|
| $F_0/F_1$ | 154111 | 689605 | 1696205 |
| $F_1/F_2$ | 259901 | 1606232 | 5211618 |
| $F_2/F_3$ | 99718 | 862378 | 3743475 |
| $F_3$ | 1346 | 26537 | 221911 |
| Total | 515076 | 3184752 | 10873209 |

The [five- and six-slot projections](tail/) give
$$
                  26537=1326+21075+4136.
$$
Thus the cohomology of $F_3$ at eight slots is zero. For any closed degree-three symbol take a rational section of the image of the projection from cycles to $F_0/F_3$, fixing pivots once. The difference from that section is a closed symbol in $F_3$ and is the bracket of a seven-slot symbol there. Lift the latter by [formula (1)](../four/lift.md) with $d=3$ and add the lift to the [power-seven generator](../#ranks). This prescription retains the forced terms in $F_3$, including both lower relative degrees from transport, the change to $A''_4$ and both terms in $Y''$. It applies to the physical coefficient once the earlier degrees have been removed.

Run `python3 -IB primary.py | cmp - primary.log` and `python3 -IB tail/replay.py`.
