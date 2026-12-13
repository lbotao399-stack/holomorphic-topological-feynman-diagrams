# All 180 bare angular values

On the original sixteen labelled edges take the first three source vectors to be the coordinate rows at 8, 9, 10 and put their negative sum at 11. At this frame the 180 graphs in the [angular list](routes.json) give exactly **92 positive, 80 negative and eight zero** bare integrals. All 172 nonzero magnitudes are distinct. For any balanced rational sources at these same four sites, multiply each answer by the fifth power of the determinant of the first three source vectors. This follows by [multilinearity in the five cycle blocks](README.md#current-and-orientation-conventions).

| Original family | New values | Scalar terms | Plane terms | Positive | Negative | Earlier nonzero | Earlier zero |
|---|---:|---:|---:|---:|---:|---:|---:|
| V8_1 | 117 | 13,726,101 | 1,551,702 | 67 | 50 | 0 | 3 |
| V8_2 | 33 | 4,578,542 | 534,128 | 15 | 18 | 1 | 5 |
| V8_3 | 18 | 1,615,816 | 294,682 | 8 | 10 | 3 | 0 |

The positive and negative columns here refer to newly evaluated graphs only. The earlier values are [236, 286, 288 and 307](direct_rank.md), with two signs of each kind. The signed zeros have indices 176, 191, 194, 220, 224, 230, 237 and 238.

## Original values

Use the [first 117 rows](path_bare.csv) and the [remaining 51 rows](more_bare.csv) with columns multiplying
$$
 1,\quad \zeta(3),\quad \zeta(5),\quad \zeta(3)^2,\quad \zeta(7).
$$
The [full records for the latter two families](more_bare.json) include original orientations, retained cycle trees, signs, scalar and plane digests, residues and boundary terms.

The [first family](path_bare.md) uses five terminal calculations. For the other two use the same signed original determinant and series integration. At index 210 the total and second-length chart used at 175 reduces 19,090,078 monomials to 426,642. For V8_2 one unmarked star gives the V7_3 graph after parallel integration. It retains the original Schwinger powers. For V8_3 two unmarked stars give a graph with one doubled side. Merge it and take the complementary powers on V7_2. The [gluing proof](README.md#exact-gluing-and-evaluation) establishes the sign and normalization. The V7_3 calculation keeps the diagonal terms until the complete single-valued sum is taken. The diagonal remainder then vanishes on all 33 inputs.

The [independent integrations](../../../notes/reviews/2026-12-13-more-bare.md) check all 51 new V8_2 and V8_3 rows by real Euler equations, with 346 Laurent orders and 18,833 calibration coefficients. The [V8_1 chart checks](../../../notes/reviews/2026-12-13-path-bare.md) include a second integration on nine controls and the [endpoint calculation](path-end/README.md) treats 163 separately. Across these two reviews 360,700 fibre determinants check the change of variables directly at the original labelled sources.

## Ordering by magnitude

The [exact ordering](angular_values.json) gives each graph index, sign and lower integer in units of $2^{-180}$. For $s=3,5,7$ integrate
$$
 \frac1{1+x}=\sum_{m=0}^{239}\frac{(1-x)^m}{2^{m+1}}
          +\frac{(1-x)^{240}}{2^{240}(1+x)}
$$
against $(-\log x)^{s-1}dx/(s-1)!$ on the unit interval. The moments of this probability measure are $(j+1)^{-s}$ by $x=\exp(-t)$. The integral on the left equals $(1-2^{1-s})\zeta(s)$ by the alternating series. The remainder lies in $[0,2^{-240}]$. The [calculation](angular_values.py) squares the two positive bounds for $\zeta(3)$, then adds the signed intervals without rounding. Each absolute value falls strictly below the top of its recorded cell.

The closest pair of nonzero magnitudes is 184 and 288. Its difference times $2^{180}$ lies between
$$
795008016614432193981349311247778199113
\quad\text{and}\quad
795008016614432193981349311247778199115.
$$
Every other adjacent difference in these units exceeds the second endpoint. This conclusion uses inequalities only and needs no conjecture about zeta values.

## Current words

Each family separately attains the full rational span of the five constants at every word length and every prescribed list of directions. In the unit frame it suffices to allow slots 14 and 15. For the two new families the bare minors on $(205,206,209,219,223)$ and $(279,281,283,291,300)$ have nonzero determinants in the [record](more_bare.json). Both slots enter vertex 11 on every witness. Hence multiplying by the sum of their currents in each requested direction preserves each row just as in the [first family](path_bare.md). The reverse inclusion is the angular theorem.

The [common support calculation](../../../notes/reviews/2026-12-13-more-bare.support.md) treats every nonsingular rational frame. The same six slots work for the 168 new rows. Allowing the earlier four as well reduces the minimum to five slots, for the specified method of recovering bare rows by conservation laws. Individual first-current tensors remain separate computations.

## Reproduction

Use the [first-family instructions](path_bare.md#reproduction) for the earlier table. For the remaining graphs and the combined order, run the following from this directory. Each completed stage can be resumed from the same archive.

~~~sh
python -B path_table.py --other
python -B angular_values.py | cmp - angular_values.json
for i in $(python -B -c 'from path_bare import extended; print(*sorted(extended()))')
do
    python -B path_bare.py --other /tmp/more-original "$i" || exit 1
done
python -B path_table.py /tmp/more-original --other
~~~
