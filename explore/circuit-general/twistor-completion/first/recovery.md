# Recovering every original current with fixed edge indices

Consider the [555 historical graphs](../kernels.json) in their original orientation, with zero-based indices. In one reading pair all the currents with a common direction in three dimensions. We ask to determine **all sixteen scalar readings** given only those at a fixed subset of edge indices. The decoder knows the graph, but receives no extra value for the direction or the resistances. It must work for all positive resistances and nonzero directions. There are two sharp results.

* For the specified historical source matrices, **ten** indices suffice. The same set works with separately computed coefficients at the [22 shifted matrices](../generic/README.md). Take
  $$
                 0,1,3,4,6,7,10,12,13,15 .
  $$
* If the decoder must also be independent of the source matrix and work for every balanced source assignment on the allowed support, **thirteen** indices suffice. Add $9,11,14$ to the previous set. In this case the decoder uses only coefficients $0,1,-1$.

Both lower bounds hold even allowing nonlinear decoders over real readings. Both upper bounds give rational linear identities before pairing with a direction. Consequently they apply slot by slot to every finite word of currents, with different directions in different slots. The integrated identities have the same coefficients. In particular in the second setting the reduction holds on the entire polynomial in the allowed sources. These are recovery statements and do not assert that the indicated sizes are necessary merely to span period channels.

## Reconstruction by conservation

Take the incidence matrix with positive sign at an edge tail. In the first setting delete its last row and call the result $D$. Write $S$ for the source matrix with the last row likewise deleted. The [calculation](recovery.py) checks rank three of $S$ in every record. If $y$ denotes a column of readings, then $Dy=Sw$ for some direction $w$. Hence
$$
                 H y=0,\qquad H=K^{\mathsf T}D,
$$
where the eight columns of $K$ are an integer basis over the rationals for the nullspace of $S^{\mathsf T}$. This enforces precisely the stated condition on $Dy$. In the source-independent setting use for $H$ just the incidence rows of the vertices outside the allowed support, which consists of the bivalent vertices and vertex 11. These rows are independent because the graph is connected.

Let $J$ be the selected indices, $M$ the missing ones, and $H_J,H_M$ the corresponding column restrictions. If $H_M$ has full column rank, choose rows $I$ making $H_{I,M}$ square and invertible. Then
$$
                  y_M=-H_{I,M}^{-1}H_{I,J} y_J .
$$
In the source-independent case the coefficients follow directly from Cramer's rule and total unimodularity. Indeed in any square incidence submatrix expand at a column with at most one nonzero entry, or, if there is none, the row sum is zero. This proves inductively that every determinant is $0,1$ or $-1$.

## Necessity

We give the argument at any source matrix where the original radial density is nonzero somewhere. Use the [chord-current Jacobian](../../twistor-wheel-periods/README.md#original-current-jacobian) on a positive projective resistance chart. The fifteen chord-current coordinates then range over a real open set. At a fixed nonzero direction the five scalar chord readings range over an open set as well, since the same nonzero linear functional acts separately on five triples.

In the first setting also vary the direction. The three independent columns of $S$ give an open set of allowed scalar divergences in their span. More explicitly, the map to the five paired chords and the three direction coordinates has surjective derivative, by its triangular blocks. These eight coordinates parametrize the entire linear space $\ker H$ since each divergence vector and list of five chord values determines the tree currents uniquely. Thus the readings contain an open set of $\ker H$.

In the second setting keep one nonzero direction fixed and vary the sources as well as the resistances. The derivative to the free scalar divergences at all supported vertices other than vertex 11 is surjective in the sources. Holding those sources fixed still gives the five independent chord variations. Hence this time the readings contain an open set of the larger kernel for the unsourced incidence equations. Each graph admits such a chart, by the nonzero historical integrals and the separate shifted witnesses for all historical zeros.

If $H_M$ fails to have full column rank, there is a nonzero kernel vector supported on $M$. Perturbing any interior reading in the open set by a sufficiently small multiple of that vector leaves every selected reading unchanged. No decoder of the stated kind can then work.

## Exact enumeration

The [receipt](recovery.json) tests all subsets at the two thresholds and the preceding sizes. In the first setting the 533 nonzero historical cases alone leave no nine-index set and exactly 138 sets of size ten. Enforcing the same conservation test on all 22 historical zeros leaves 131, and all 131 pass also on the shifted assignments. The count 131 concerns the conservation test on those zeros. The necessity proof uses only nonzero charts. In the second setting there is no twelve-index set, and there are exactly 21 sets of size thirteen. By monotonicity these tests exclude every smaller size as well.

For the first successful set in lexicographic order the script takes the first independent rows in order, recovers the rational matrices, checks the defining equations and hashes all the resulting entries. It uses the integer nullspace returned by python-flint in the first setting. The largest absolute reconstruction coefficients in this choice are 82 and 1 respectively. Run here with

~~~sh
python3 -B recovery.py | cmp - recovery.json
~~~
