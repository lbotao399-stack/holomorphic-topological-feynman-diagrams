# Removing the sixth relative derivative

The [strict quadratic coefficient](../) at determinant four can be taken to have relative degree at most five, preserving the first physical equation. This uses the full strict vector complex at the leading degree.

## The test

Write $k$ for half the difference of the two potential momenta, $h$ for vector count and $b$ for the leading differential, the strict vector bracket. The potentials have the same polarization $u$ in the tests. Polarization recovers the symmetric tensor. The [five-variable character](../dimensions.py) with the $(6,2)$ potential symbol gives
$$
             95353\xrightarrow{\ b\ }292135\xrightarrow{\ b\ }479139
$$
at $h=7,8,9$. For a vector polarization $v_i$ let $g_i=k(v_i)$. Use the [distinguished slots](../seven/) in the trial columns and test the diagonal at exactly $r$ nonzero $g_i$. There are four determinants, so at least two of the six copies of $k$ must pair with vectors. The bracket at a distinguished slot preserves the requirement of at least $r$ such nonzero values. The ranks on the diagonal therefore add.

## Lifting the actual columns

For $r=3,4$ the two $u$ entries are in separate determinants each containing $k$. For $r=2$ all four determinants contain $k$. In the [generator](three/coupled.hpp), a potential may occur also as a pairing $u(v_i)$ with an ordinary slot. For each such pairing choose a separate determinant containing $k$ and no potential. Keep its other arguments fixed and denote it by $D$. Make the replacement
$$
               D(k) u(v_i)\longmapsto D(k)u(v_i)-D(u)g_i .
$$
There are enough separate determinants even with two such pairings. The result is invariant under $u\mapsto u+ck$ for any scalar $c$. Each correction has at least one additional distinguished vector and vanishes together with its bracket on the diagonal test. Thus the computed values already test lifts satisfying *both* potential gradient conditions.

For $r=5$ there is only one determinant with $k$ and for $r=6$ none. The [upper columns](high/crossed.cpp) put at most one potential in such a determinant and use
$$
                   g_i u(v_j)-g_j u(v_i)
$$
for each of the other potential entries, with the pairs disjoint. Expand these alternating pairs before grouping slots. Each term still has the same $r$. Use the sign of the permutation moving the distinguished slots last, then alternate equal orders in each group. The signed sum over choices of distinguished slots recovers the full alternating column. At diagonal count there is just one possible set for each probe. The $r=5,6$ probes are stored together, with one column supported at one count in this diagonal test. The omitted off-diagonal part cannot lower the sum of the two diagonal ranks.

## Successive ranks

The second filtration uses the sum of excesses on the distinguished slots. An ordinary bracket preserves this sum, whereas action on a distinguished slot lowers it. For $r=2,3$ propagate kernel vectors into later rows as in [the block calculation](three/). At two distinguished slots and $h=8$, the weight-six columns may be omitted for a lower bound. The stages use weights $4,5$ together, then $3$, then $2$. The [incoming probes](two/solve.cpp) include all weights through seven. The negative probe budgets in the last two outgoing stages denote [fixed counts by order profile](three/stage.hpp).

| $r$ | Incoming ranks | Outgoing ranks |
|---:|---:|---:|
| [2](two/verify.log) | $17754+14031+8749=40534$ | $17187+29898+28120=75205$ |
| [3](three/verify.log) | $33287$ | $99911$ |
| [4](high/verify.log) | $90+587+1630+4589=6896$ | $2467+8567+22858=33892$ |
| [5 and 6](high/verify.log) | $201$ | $2209$ |

These are ranks on explicit tests over $\mathbb F_{17}$. All sample sizes, including signed estimates used by absolute value for the upper probes, affect only the number of trials. No dimension of a distinguished quotient is assumed. Every test lifts to characteristic zero as in the [preceding degree](../seven/#rank-witnesses). The two lower bounds and $b^2=0$ imply
$$
       \dim H^8(b)_{d=6}\le292135-80918-211217=0 .
$$

Lift a degree-six primitive by the [transverse lifting formula](../#relative-symbols), add it to $Z_2$ and use the full power-seven generator there. Its change to the power-fourteen coefficient starts at three field strengths. Thus $Y''_1=Y'_1$ remains fixed. The new quadratic coefficient has degree at most five in $k$. The three-field-strength equation still requires cancellation of its self-bracket or a further simultaneous change.

Run `python3 -IB replay.py` to [rebuild the witnesses](replay.py). The two larger blocks run sequentially. No saved kernel or external matrix file is required.
