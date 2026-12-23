# Elimination of the degree-seven coefficient on the regular frame

Use the [same solution through order six](../../frame-insertion.md#one-choice-at-order-four) and the [degree-seven insertion](lower.md#the-degree-seven-input). On the [regular transverse-rank-three frame](puncture.md) the entire coefficient of the degree-seven generator in the seventh obstruction vanishes. This includes its products with the degree-five generator.

## The last scalar calculation

The closed input $\Delta_7 I_6$ has ordinary degree $13$ and principal weight $45$. Hence $T=9$, $h=T+12-13=8$ in the [translation quotient](pairs.md#weight-bounds-and-filtrations). At exterior count $n=7$ the exterior second index sum $m$ and signed form count $L$ obey
$$
               m-L=\frac{2T-5+h+n}{4}=7.
$$
The [cost bounds](ranks.md#finite-ranges) give $-7\le L\le7$ and $2p\le37$ for a pole $p>1$. The neighboring spaces change $(n,h)$ by $(-1,1)$ or $(1,-1)$, so the upper bounds there are $L\le8$ and $2p\le38$. The [coefficient count](seventh-counts.py) uses the exterior product over all nontranslation vector letters except $A_{1,0}$, and the symmetric product over form letters of index sum at least two or three according to the pole. Applying the three prefixes of the translation quotient gives the [dimensions](seventh-counts.log)
$$
               4\,352\,903\longrightarrow 7\,216\,319
                                  \longrightarrow7\,505\,050 .
$$
In particular $L=-7$ has 34 incoming columns and $L=8$ has 15 outgoing rows, even though both have zero middle dimension.

Use the [signed-length calculation](seventh-stream.md#the-ranks-on-overlapping-intervals) modulo $251$. The incoming transfer on $[-7,0]$ and the outgoing transpose on $[-1,4]$ give at the common lengths
$$
 \begin{aligned}
   576879-317597-259282&=0,\\
   815671-380364-435307&=0 .
 \end{aligned}
$$
The outgoing calculation through $L=2$ leaves deficits five at $L=1$ and seven at $L=2$. Extending to $L=3$ adds twelve pivots, giving
$$
 \begin{aligned}
 1074653-438747-(635901+5)&=0,\\
 1579525-610409-(969109+7)&=0 .
 \end{aligned}
$$
For $L=5$ and $6\le L\le8$ use separate two-sided transfers. All intervals include every pole. Leading spaces of the two directions at a common length are orthogonal by composition. The [combined ranks](seventh-coefficients.log) thus give
$$
                 7216319-3042824-4173495=0 .
$$
The reductions supply lower bounds over characteristic zero by the [minor argument](ranks.md#rank-computation-and-checks). Vanishing of the composition makes both ranks exact.

## Returning to the physical residual

At $h=8$ the [count bound](seventh-eleven.md) permits precisely $3,7,11,15$. Including the [outer two counts](lower.md#finite-ranks) and [count eleven](seventh-eleven.md), the four differences of dimension and consecutive ranks are
$$
 \begin{array}{c|r}
  n & \text{difference} \\ \hline
  3&20888-1211-19677=0\\
  7&7216319-3042824-4173495=0\\
 11&3556401-3001739-554662=0\\
 15&523-523-0=0 .
 \end{array}
$$
The remaining terms of the scalar differential after curvature substitution raise count by at least five. Subtract the full differential of each leading primitive successively. Since [all further group insertions vanish](lower.md#the-degree-seven-input), this gives a primitive for the entire restricted input.

In the absolute supported complex before eliminating the pairs, call the restricted input $B$. For $Q$ the classical differential and $V_J$ the first Hamiltonian variation, the [projected equation](../../mixed-physical.md) is $QB=0$ with degree-seven obstruction class $[V_J B]$. The lift uses $\Delta_7 I_5=0$ and the supported comparison in degrees $13,16$ at weights $45,55$, respectively. The calculation gives $B=QH$ in this complex, so
$$
                      V_J B=V_J QH=-Q(V_J H).
$$
The variation is defined on the ambient supported complex by the quotient rule. The argument does not differentiate a primitive defined only on a smaller slice. The [degree-nine component](../../frame-insertion.md) was already zero. The [degree-five calculation](seventh-nine.md) and [detection by the three insertions](cube.md#detection-by-group-insertions) now leave just the [two possible scalar coefficients](bianchi.md), with both first-jet parameters regular.

Run `bash seventh-seven.sh | cmp - seventh-seven.log` for the [rank calculation](seventh-seven.log). Run `python3 -IB seventh-counts.py | cmp - seventh-counts.log` and `python3 -IB seventh-coefficients.py | cmp - seventh-coefficients.log` for the dimension and rank comparisons.
