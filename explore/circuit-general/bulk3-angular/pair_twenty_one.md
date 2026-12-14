# Independent charges on all 210 pairs

[Arithmetic and rank data](pair_twenty_one.json) ·
[Elimination and support tests](pair_orbits.py) ·
[First and ordered calculations](first_last.md) ·
[Combined fields](joint_903.md)

Use the original sixteen labels on
$$
 76,82,90,95,96,109,116,127,130,135,144,146,148,149,151,
 152,154,156,157,182,196.
$$
Assign a nonzero balanced charge at $8,9,10,11$ independently on
each graph. Treat the five coefficients of
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ as formal coordinates.

For every two different graphs the [sharp common label and
unequal budget tables](pair_orbits.md) hold with the **same**
ordered labels $0,1,3,7,11,5$. In particular supplying both bare
rows, the first three labels suffice over every number field of
degree indivisible by nine. Four are necessary and sufficient
over the reals or algebraic closure. Without either bare row,
five are necessary and sufficient over the algebraic closure.
The receipt checks the two orientations of each budget by the
same maximal-minor spanning test at prime $1000000007$.

Exactly one eight-set has both full pooled rank on every pair
and a pointwise constant available by conservation on each graph,
$$
                  \{1,4,5,10,12,13,14,15\}.
$$
There is no smaller such set. Delete the chosen edges, test that
all four source sites belong to distinct components, and use
the degree-four spanning test for the pair after both bare rows.
The constant supplies each bare row and inserts ones at unused
positions. Thus for each pair of graphs and **any two nonempty
ordered lists** of nonzero charges, varying every slot over just
these eight labels gives pooled rank five.

## Single and paired failures

Call a single graph defective when its first span using all
labels has rank four. Call a pair defective when labels $0,1,3$
with both bare values fail to give rank five. All defective
pairs form a matching. No single defect can lie on the matching.
Conversely every disjoint selection of this kind occurs over
the reals, including either choice of orbit for a single
defect on graph 82.

| Single or pair test | Number of tests | Exceptional points per test | Total real points |
|---|---:|---:|---:|
| Singles other than 82 | 20 | 10 | 98 |
| Single 82 | 1 | 1 rational and 9 conjugate | 4 |
| Pairs | 210 | 9 | 1,102 |

Indeed the two bare rows are independent. In their common
annihilator, each graph gives a ternary cubic as the determinant
of its three charge equations. The [two-cubic argument](pair_orbits.md)
applies on all 210 pairs. The resultant has degree nine and is
irreducible and separable. Each root determines a unique common
functional and a unique pair of projective kernel lines, and the
pair determines the root. The counts of tests with $1,3,5,7,9$
real roots are respectively $16,62,50,44,38$. Each kernel line
alone has degree nine. Otherwise maximality of $S_8$ in $S_9$
would make it rational. Its three linear equations on the common
functional would then vanish on all nine points. No line can contain
them, so this would force a zero determinant polynomial.

The single-graph calculations give twenty degree-ten fields and
the degree-nine orbit on 82, alongside its rational direct dipole.
The 231 independent discriminant signs in the receipt and the
squarefree factor patterns give joint splitting group
$$
                    S_{10}^{20}\times S_9^{211}.
$$
The proof by quadratic subfields is the same as for the
[fifteen-graph result](pair_orbits.md). In particular the
degree-nine field from 82 is disjoint from every pair field.
This excludes shared charges even when the two degrees agree.
A rational single defect on 82 cannot participate in a pair
failure either.

For $r$ prescribed disjoint failed pairs, $s$ prescribed single
defects outside 82, and $\epsilon=1$ for a prescribed nonrational
single defect on 82 or zero otherwise, the least field degree is
$$
                         9^{r+\epsilon}10^s .
$$
It divides every degree of realization. Necessity follows from
the independent point fields. For sufficiency choose one real
point for each requested orbit, the rational point on 82 if
requested and rational nondefective charges elsewhere. An extra
failed pair would either meet a prescribed failure or involve a
rational charge. Both are impossible.

~~~sh
python3 -B pair_orbits.py 82 109 116 152 154 196 | cmp - pair_twenty_one.json
~~~
