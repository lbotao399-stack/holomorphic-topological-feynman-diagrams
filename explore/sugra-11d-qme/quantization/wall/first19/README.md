# First brackets of eighteen-slot products at nineteen gauge letters

Use the [eighth-order comparison](../minimal/) with one further restriction. Omit the products of $M_{(8,4,4)}$ with any positive number of external metric factors. This removes a direct sum of subcomplexes, since a bracket substitution acts within a factor. Neither of the chosen relation images requires such products. The first relation has only seventeen initial slots. The second has type $(12,6,1)$, with first row too long for $M_{(8,4,4)}$ times one metric at nineteen. Its substitutions therefore also avoid these products. The [character test](check.py) gives no omitted copies on the [two-vector support](../two8.md) at eighteen or the [one-vector and scalar supports](../shear8.md) at nineteen and twenty respectively. Thus all three cokernel steps are unchanged. The [bracket kernel test](../bracket18/) at eighteen is unchanged as well.

Consider the 101 remaining types of the [nineteen-letter two-vector test](../minimal/replay.log). In any evaluation relation, the part with eighteen initial slots is zero. The rank is $986+15=1001$ copies. This statement concerns the first-bracket part alone. Terms starting on fewer slots still require separate tests.

## Root triple

Restrict three inputs to the root algebra of $H=e_7-e_8$ and the other sixteen to the perpendicular Cartan. Only brackets involving the three root inputs survive. Two brackets leave one root-algebra input, on which an invariant has zero restriction. Hence products starting on at most seventeen slots vanish. In a product with exactly one bracket, all three root-algebra entries lie in one invariant factor. Its restriction before taking this bracket is the invariant bilinear form on the two root entries, determined by evaluating both at $H$. After the bracket, this gives the alternating triple up to a common nonzero scalar.

For the first test the spectator Cartan arguments are totally isotropic. An external metric must then carry the entire root triple. Apart from the first tetrahedron of type $(11,5,2)$, every remaining contribution has spectator shape of at most two rows. Indeed the only terms without a metric are symmetric or binary, and after removing an active metric the remaining sixteen initial slots have either another metric or two octics. This is where omission of the mixed tetrahedron with metrics is used. Consequently any three-row spectator projection tests the first tetrahedron alone.

## The first tetrahedron

For the [polynomial of type $(11,5,2)$](../tetra18/README.md#the-two-eighteen-letter-colours) use the [two-$H$ expansion](../minimal/README.md#the-first-tetrahedron-alone-at-nineteen). At each weight below, enumerate the coefficient indices $i,j,k,a,b,c$ in $\{0,1,2\}$ satisfying
$$
 i+j+k=2,\qquad (11-i-a-b,5-j+a-c,2-k+b+c)=\nu .
$$
Solve the same two raising equations over the rationals, including the lowering factorials. The [calculation](tetra.py) gives one highest combination at each weight. On the first [isotropic sample](../tetra18/verify.py) the nonzero values modulo $1009$, with doubled roots and common $1/4$ omitted, are

| $\nu$ | $(11,4,1)$ | $(11,3,2)$ | $(10,5,1)$ | $(10,4,2)$ | $(9,5,2)$ |
|---|---:|---:|---:|---:|---:|
| Value | 891 | 113 | 353 | 584 | 240 |

The [path test](../seventeen/mixed.md#bracket-insertion) applies to any intermediate shape obtained by deleting one box from $(11,5,2)$ and containing $\nu$. The initial pair is horizontal. The final nineteen-letter shape must differ from $\nu$ by a vertical triple. The [receipt](replay.log) lists intermediate shape and spectator shape for every such path in the tested types. It gives a nonzero test at each of thirteen types of multiplicity one. At $(11,5,2,1)$ use the two paths
$$
  (10,5,1)\subset(10,5,2),\qquad
  (11,4,1)\subset(11,4,2).
$$
Neither cross inclusion holds, so the two columns are independent. This accounts for all fifteen copies of the first tetrahedron.

## The remaining products

The [remaining tests](first.cpp) allow arbitrary Cartan spectators perpendicular to $H$. For each external row label take a Cartan vector and a three-coordinate root-algebra vector. Evaluate the coefficient with exactly three root entries. Equivalently sum over the third root position after specifying a bracket pair, multiplying by the determinant of the three root-algebra vectors in that order. All spectator permutations are included by polarizing the chosen test. Alternate the row labels within each Young column. Where two or three root entries come from one Young column, order their labels and restore the factorial. This retains the relative factors in the sum over the third position.

Use the [earlier families](../old18/README.md#first-restrictions) $0,8,12,14,88,66,77$ and the [marked octic and twelfth trace](../h119/README.md#the-first-bracket) $711$. The first four give respectively only metrics or a single indicated symmetric trace with metrics. Family $88$ uses two octics. Family $66$ uses the two sixth powers with the squared tensor Casimir. The last two families pair marked slots of two octics or of an octic and a twelfth trace. Complete each product to eighteen initial slots with metrics. These unprojected binary factors are available by the comparisons through [sixteen](../sixteen/) and on [all binary types at eighteen](../pairs18/). Their binary initial types at eighteen cannot involve the omitted three-row factor.

In the [columns](columns.txt) a record gives the shape, multiplicity and the tests. Each test gives a family, the bracket location and the permutation, separated by slashes. The positions start at zero down consecutive Young columns and are written in base 36. Use the first two positions in the bracket. Location zero or one puts it in the first or second high row, respectively. Fill the other slots of those rows in order, then the metric pairs. The third root entry must be in one of the same high factor's rows, hence in the same octic for $88$. Location two puts the bracket and the next position in a metric. Fill the high rows next, then the remaining metrics.

The code sums over representatives of opposite pairs of roots. For traces the powers are even. For the marked pairings the two odd powers compensate both root signs of the inner product. For $66$ average the [root weight](../../../../type-i/exceptional/fourth.md#two-cartan-tests) over both signs. At absolute inner products $0,1,2$ the weights become $12,17,34$, hence $12+5(r,s)^2+2\mathbf1_{r=s}$ on the representatives. All discarded constants are common to the whole input column. The remaining families attain rank 986 on 87 types, including types already tested on the first tetrahedron.

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. Each pivot modulo $1009$ gives a characteristic-zero lower bound.
