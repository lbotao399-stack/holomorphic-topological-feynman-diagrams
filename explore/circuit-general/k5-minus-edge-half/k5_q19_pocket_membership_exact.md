# q19 first-two-pocket exact scalar K5 memberships

Let \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\). This package proves that **477 specified positive-deficit integrals at \(q=19/2\) belong to \(V\)** in the same convergent scalar and projective normalization as the earlier q17/2 theorem. It does not give the full q19 span, identify a new constant, or claim an arithmetic obstruction for any other individual orbit.

## Arithmetic and provenance of the pocket matrix

The 819 canonical columns consist exactly of the 522 orbits of sorted deficit partition \((1,1,1,7,9)\) and 297 of \((1,1,1,8,8)\). Enumerate them using the reduced first-two-pocket transfer, then check strict convergence of each canonical tuple. The generators are:
- 623 strict same-pole position IBP rows rooted inside the two pockets, with a high-deficit reference. Every source and each of the six original shifted terms obeys the edge bounds, all ten triangle bounds, all five K4 bounds, and full homogeneity before dropping anything. The positive surviving columns stay in the pocket union.
- 1,860 distinct strict same-pole positions rooted at directly resolved upper sources whose sorted deficits are \((0,1,1,8,9)\) and reference is the zero-deficit vertex. The base term drops because this is a nonpositive source. All lower-dimensional bounds are again checked on all six uncombined shifts, not just on retained terms. The candidate source list is exhaustive for these scoped rows: reverse one requisite edge transfer from an admitted pocket target. A high integrated vertex has a surviving positive term that transfers from the edge joining the high vertices and increases the reference-to-other-high edge, so this reverse move finds its source. A low integrated vertex has a surviving negative term decreasing its edge to a high and increasing its reference edge, so the corresponding finite reverse list finds it as well.
- 310 distinct pure pocket q17-to-q19 shift rows from the 146 lower sources of sorted deficits \((0,0,1,8,8)\). These combine the high-high mark and the two ordinary-minus-mark leaf-attachment indicators. The specialized lower source census has one low-triangle layer: its three low indices sum to nine, the high-high index is eight, and the two high-column gap sums are seven. The replay tests every one of the 125 uncombined cotree shifts of each selected lower source for the strict upper geometry. Marked/ordinary RHSs belong to \(V\) by the established sharp q17 theorem; nonpositive upper terms dropped from any row belong to \(V\) directly.

Keep exact indexed cotree multiplicities, merge only after canonicalization, and divide each nonempty homogeneous projected row by its signed integer content to obtain a deterministic primitive row. The union contains 2,793 distinct integer rows. Row provenance is the original position base plus the integrated/reference vertices, or the original lower tuple plus mark and optional ordinary-minus-mark flag.

## Exact two-stage certificate

There are 29 low-triangle index-multiset fibers. Of the 2,793 rows, 1,384 lie within a single fiber, and 1,409 connect fibers. Over the rationals, the block-diagonal, within-fiber part has rank 670, leaving 149 free coordinate directions. Exact RREF gives a linear expansion of every original orbit coordinate in those 149 directions. The bridge rows in the reduced coordinates have exact rational rank 141. Thus the full rank of this scoped system is \(670+141=811\) and its nullity is eight. Substituting once more shows that the coordinate functional is identically zero for exactly 477 of the 819 original orbit labels. Each of those individual values belongs to \(V\); the other 342 labels are not settled by this subsystem. This reasoning does not require modular nullspace reconstruction and does not infer individual membership merely from the rank.

The replay emits the full sorted 477-label body and both row/label digests. It also expresses two chosen singleton rows as exact rational signed combinations of the original positioned or marked-source rows, and verifies the unprojected label recipe via a small standalone checker. These witnesses do not require a complete q19 coefficient table. The explicit two-fiber weighted null vector in the companion fiber analysis is compatible with the observed residual directions and is not claimed to span the entire eight-dimensional kernel.

## Two exact values

In this normalization, the value at label `1289889282` is

`(4286294737/9592728924979200) pi^5 - (1726856703/38280596832649216) pi^7`.

The value at label `1289899281` is

`-(8949931/120916751155200) pi^5 + (184041/18691697672192) pi^7`.

Run [the first ten-row value replay](k5_q19_first_positive_value.py) and [the second eleven-row replay](k5_q19_second_positive_eleven_rows.py) with `--evaluate` to evaluate the exact physical right-hand sides. The first uses one lower-pole scalar and 74 directly reducible upper scalars, and the second uses the first result and a strict position relation. The [full strict-cut verifier](k5_q19_two_witness_all_cuts.py) checks all 1,022 proper edge subsets for each involved tuple; the minimum doubled margin is one at both poles. The [477-label list](k5-q19-pocket-477-labels.txt) carries membership certificates, not 477 individually evaluated coefficients.
