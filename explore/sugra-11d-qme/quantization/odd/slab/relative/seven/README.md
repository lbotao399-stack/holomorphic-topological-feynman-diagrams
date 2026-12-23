# Splitting the degree-seven vector bracket

Use the [relative leading symbol](../) of degree $d=7$ in the two form-potential momenta. The [five-variable enumeration](../dimensions.py) gives dimension $36833$ at eight strict vectors. The strict differential is the vector bracket $b$.

## Distinguished vector slots

Write the vector waves as $(q_i,v_i)$ with $q_i(v_i)=0$ and put $g_i=k(v_i)$ for the relative momentum $k$. In a contraction choose $r$ vector slots whose polarizations occur only in the factors $g_i$. Put these distinguished slots last and alternate in the two groups of vectors separately. The actual column on all vector slots is the signed sum over all subsets of $r$ distinguished slots. Keep the relative order within each group when moving its members together.

Each [candidate](../waves.hpp) contains four determinants, with $k$ in exactly $7-r$ of them. One of these also contains both potentials. All remaining vectors pair with momentum covectors. Hence the leading symbol has the required transversality and is odd in $k$, alternating in the two potentials. We evaluate at $k=e^5$, taking $g_i=0$ except at $t$ slots with $g_i=1$. A column with $r>t$ vanishes. Its bracket differential also vanishes since
$$
 k\big(q_j(v_i)v_j-q_i(v_j)v_i\big)=q_j(v_i)g_j-q_i(v_j)g_i .
$$
This triangularity is sufficient for adding rank bounds from different $r$. The [sampling table](samples.in) supplies trial sizes, with the two strings listing the vector excess orders in the ordinary and distinguished groups. No dimensions of graded quotients are inferred from those sizes.

For arbitrary $t$ evaluate the differential by summing over the $r$-subsets of the $t$ nonzero positions. For each subset move its slots last with the exterior sign. With indices starting at zero the differential in this ordering is the sum of the following operations.

* For two ordinary slots $i<j$ use the vector bracket with sign $(-1)^{i+j}$, putting it first.
* For ordinary $i$ and distinguished $j$ put momentum $q_i+q_j$ in slot $j$ and replace $g_j$ there by $q_j(v_i)g_j$. Delete $i$ and use sign $(-1)^{i+1}$.

Indeed the second operation is the first term of the displayed bracket in a distinguished slot. Moving the result of that bracket from first position to position $j-1$ accounts for the sign. The opposite term is counted by interchanging which member of the pair is distinguished, with the exterior sign of that interchange. This enumeration still applies when an ordinary slot has nonzero $g_i$. Restore nondecreasing orders separately in each group with exterior signs. Extract a slot of order $a_i+1$ by scaling $q_i$ as in the [degree-eight calculation](../#replay).

## Rank witnesses

The [diagonal tests](solve.cpp) take $t=r$. Combining $r=3$ and $r=4$ adds the $t=4$ test of the $r=3$ columns just described. In this step retain pivot evaluation columns for the two diagonal matrices and 128 further evaluations at $t=4$. The resulting rank is again a lower bound for the full differential over the rationals. To lift each sample, fix its fifth polarization coordinate and solve transversality with a nonzero pivot among the first four components of $q_i$.

| Distinguished slots | Incoming rank | Outgoing rank |
|---:|---:|---:|
| 6 | 32 | 206 |
| 5 | 614 | 2578 |
| 4 | 4082 | 10517 |
| 3 | 7446 | 11353 |
| 3 and 4 | $7446+4082$ | $21875$ |

The coupled test adds five ranks. Hence
$$
 \begin{aligned}
 \operatorname{rank} b_{7\to8}&\ge32+614+4082+7446=12174,\\
 \operatorname{rank} b_{8\to9}&\ge206+2578+21875=24659,\\
 \dim H^8(b)_{d=7}&\le36833-12174-24659=0 .
 \end{aligned}
$$
By lifting a primitive and subtracting its full transport differential, the representative of the quadratic coefficient may therefore be taken of relative degree at most six. This leaves the lower-degree equations.

Run `python3 -IB replay.py` here to reproduce the [rank transcript](verify.log).
