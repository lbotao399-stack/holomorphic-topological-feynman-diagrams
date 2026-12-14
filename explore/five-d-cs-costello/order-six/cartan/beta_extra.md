# Quantitative bound for the 23 negatives at a cut

Use the 23 strictly negative disks in [the height census](height.json).
Their periods were dropped in obtaining
[the signed bound over the 45 cut disks](height_upper.md).
Consequently a lower bound on their combined magnitude can be
subtracted once from that upper bound.

Group just these disks by the [same interior network rule](mesh_total.md).
The [input table](mesh_extra.json) has six classes. All 27,467,181
nonzero coefficients on these graphs are negative. For each
monomial apply the eight sweeps of the
[integer beta estimate](beta_merge.md), with the listed order of
the internal edges followed by ground edges in increasing vertex order.
No term rounds to zero.

| Network in this group | Negative coefficients | Lower bound on magnitude in units of $10^{-20}$ |
|---:|---:|---:|
| 0 | 3,581,675 | 806610809714 |
| 1 | 1,126,023 | 393953137819 |
| 2 | 5,621,380 | 1055556984864 |
| 3 | 2,697,608 | 268278740657 |
| 4 | 11,034,829 | 641468788464 |
| 5 | 3,405,666 | 34725322448 |

Before rounding the six [integer sums](beta_extra.json) to the
displayed units, the total magnitude exceeds
$$
 \frac{2638211753675845852166061644704}{2^{112}\cdot512\pi^3}
             >\frac{3200593783969}{10^{20}}.
$$
The second inequality uses $10^{20}\pi<314159265358979323847$
as in [the sign test](mesh_sign.md).

With the streams of [the cut calculation](atlas_cuts.md) the replay is

~~~sh
python3 -B mesh_extra.py /tmp/atlas /tmp/extra | cmp - mesh_extra.json
python3 -B beta_extra.py /tmp/extra | cmp - beta_extra.json
~~~
