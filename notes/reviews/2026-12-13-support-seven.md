# Seven-loop ladder in reversed endpoint order

I checked the [seven-loop reduction](../../explore/circuit-general/source-support/ladder.md)
with a different set of endpoint expansions. In particular the
two-forest numerator is one half the derivative of $U$ in the
direction $(1,1,-1)$ on the two last spokes and the hub edge.
The scalar powers $8,8,2$ at $q=9$ give no boundary in any of
these integrations by parts. Once the lowered Gamma factor
is restored the signs are $+,+,-$. As a separate normalization
check, the [positive forest calculation](2026-12-13-support-period.md)
agrees at two through five loops without lowering the dimension.

For seven loops the [alternate replay](2026-12-13-support-seven.py)
exchanges the two fixed hubs **before** choosing the independent
columns of both endpoint systems. The first local bounds are now
$(1,5,5)$ and the second remain $(4,4,5)$. The program exchanges
the solutions back for an exact coefficient comparison with both
original functions. For integration it retains the reflected
coordinates and places the right half first in the choice of the
third hub. This preserves the center powers $(1,1,4)$ and the
two equal connecting powers. Exchanging the halves also preserves
the measure.

| Order | Plane rows | Ordinary simple poles |
|---|---:|---:|
| Original | 30,119 | 241 |
| Reflected with reversed halves | 35,453 | 249 |

Both use the same plane integrator. The alternate calculation
leaves no diagonal residue and the [coefficients](2026-12-13-support-seven.json)
agree separately on all seven channels, including
$-70967551/7886282342400$ on $\zeta(3)\zeta(5)$ and
$567188446871/117690693120$ on $\zeta(9)$.

~~~sh
python3 -B 2026-12-13-support-seven.py | cmp - 2026-12-13-support-seven.json
~~~
