# Independent check of the signed orders

For the [five nonplanar orders](../../explore/circuit-general/source-support/signed_orders.md)
the [replay](2026-12-13-signed-orders.py) constructs the starting
polynomial by the [integral cycle minor method](2026-12-13-orders.md).
It uses the bulk scalar implementation of compatibility reduction
and a base-eight encoding of the successive leading monomials.
Each translation of the valuation vector into an integer is
injective on the tested differences by the same bound as before.
All terminal divisor sets are empty.

| Case | Trees | Sum of divisor counts | Sum of compatibility counts | Scales with two letters | Weight bound |
|---:|---:|---:|---:|---:|---:|
| 4 | 225 | 86 | 287 | 2 | 7 |
| 14 | 385 | 94 | 308 | 2 | 9 |
| 15 | 400 | 104 | 418 | 3 | 9 |
| 32 | 671 | 116 | 492 | 5 | 9 |
| 42 | 605 | 116 | 492 | 4 | 9 |

Of the sixteen scales with two letters, fourteen have $-1,1$
and two have $-2,-1$. The latter occur in cases 32 and 42 at
zero-based steps 11 and 10 respectively. All other scales
have a single nonzero letter $1$ or $-1$. The
[receipt](2026-12-13-signed-orders.json) gives the steps and
codes for each two-letter scale. Every component of a leading
valuation difference has absolute value at most one, so the
later-angle contribution in the [ordered contour argument](2026-12-13-orders.md#endpoint-and-weight-checks)
is bounded by one seventh of the current angle.

After shuffle separation within each common scale, divide the
variable by the unit phase and, for the same-sign pair, also
by the common sign. These operations change endpoint logarithms
by rational multiples of $i\pi$. In the same-sign case the
punctures are now $0,1,2,\infty$. Translation by $-1$ gives
$-1,0,1,\infty$, with endpoints $-1,\infty$. Translation
preserves the initial tangent and has derivative one at infinity
in reciprocal coordinates. For the opposite-sign pair no
translation is needed. In both cases split along the real arcs
with detours at tangents. Reflection of $[-1,0]$ and inversion
of $[1,\infty]$ reduce all straight pieces to $[0,1]$, preserving
the four punctures. The intervening tangent arcs give powers of
$i\pi$ with rational coefficients. Thus taking real parts gives
level-two Euler sums with the counted weight. In particular the
translated interval introduces no new letters. The initial star
removes two units of weight, and the complete-residue exclusion
removes one more in cases 4, 32, 42, using exterior inversion in
case 4.

~~~sh
python3 -B 2026-12-13-signed-orders.py | cmp - 2026-12-13-signed-orders.json
~~~
