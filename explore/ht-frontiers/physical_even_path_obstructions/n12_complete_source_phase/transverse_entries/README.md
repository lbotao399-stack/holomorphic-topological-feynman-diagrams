# Quantitative transverse entries of the verified twelve-loop phase

At each exact boundary root of `B(y)=A(0,y)`, with `w=xi/2` and `y=1/g0`, implicit differentiation yields `d xi*/dg0 = 2 y² B'(y)/A_w(0,y)`. The [full phase certificate](../ALL_G_PHASE.md) gives the two simple boundary roots. Interval endpoint bisection preserves their directed signs. To bound the derivative quotient sharply, the replay uses a Bernstein enclosure of `2 y² B'(y) - r A_w(0,y)` in which the two terms use the same independent coefficient boxes, so their common coefficients are not decorrelated.

| Entry as g0 increases | Outward range for d xi*/dg0 |
|---|---:|
| First, g0 between 0.12324 and 0.12910 | [203.49, 229.94] |
| Second, g0 between 508.29 and 509.18 | [0.0000077413, 0.0000077684] |

The exact rational receipt is included. Run `python /path/to/transverse_entries/replay.py /path/to/receipts/coefficient_box.json` from a fresh working directory and compare its output `receipt.json` with the archived one. The input box hash is pinned. This comparison bounds actual local slopes at each boundary, not the slope throughout each physical branch.
