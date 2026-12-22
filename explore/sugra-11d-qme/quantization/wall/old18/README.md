# The old colour model on the seven new comparison types

On all seven types in the [tetrahedron calculation](../tetra18/README.md), evaluation of the [order-seven model](../support/README.md) is injective. Thus adjoining the four indicated new generators gives isomorphisms on the first five rows of that calculation. On $(12,6,1)$ and $(10,6,3)$ evaluation is onto with one relation each, with the nonzero projections proved there. This concerns ordinary colour tensors before substitution of the jet labels.

The argument on six types uses the [cyclic projections](../cyclic19/README.md), the [orthogonal kernel comparison](../kernel/README.md) and the two tests below. The seventh type has a direct rank test.

## First restrictions

For the free Lie algebra $L$ write $C_k=(\operatorname{Sym}^k L)_L$ and $M_\lambda=(S_\lambda L)_L$. Call the number of initial slots the sum of the sizes of the generators in a product, including two per metric, before substituting Lie words. At eighteen letters test the terms with eighteen initial slots by restriction to the Cartan. At nineteen test the terms with eighteen initial slots by taking three arguments on the root $\mathfrak{sl}_2$ of $H=e_7-e_8$ and sixteen on the perpendicular Cartan. All earlier terms vanish in the respective tests. Indeed a bracket with a spectator is zero. Two brackets on the three root arguments leave only one root-algebra entry, on which an invariant has zero restriction. A member of a product separately obeys the same condition.

The [counts](counts.py) use the unbracketed generator times an even-row metric product at eighteen. At nineteen take exactly one first bracket, either on the high factor or on a single metric. In a product of two octics the first bracket picks out one octic and leaves the other symmetric. The character of the first bracket is the degree-one excess of its cyclic or diagonal quotient. There is no contribution from $(15,3)$ or from $(5,5,5)$ with any metric products on the six shapes. In particular there is no odd starting degree to treat. The established [action bounds](../action/README.md) apply throughout.

| Shape | First restriction rank | Orthogonal kernel $K$ | Independent-row kernel $P$ | Other seventeen-letter descendants | Tested rank at cyclic degree eighteen | $M_{(8,4,4)}$ without metrics |
|---|---:|---:|---:|---:|---:|---:|
| $(11,5,2)$ | 5 | 1 | 1 | 0 | 0 | 0 |
| $(9,6,3)$ | 3 | 1 | 0 | 1 | 0 | 2 |
| $(13,5,1)$ | 21 | 12 | 5 | 1 | 6 | 0 |
| $(11,7,1)$ | 19 | 12 | 5 | 1 | 6 | 1 |
| $(12,6,1)$ | 15 | 7 | 4 | 0 | 3 | 0 |
| $(10,6,3)$ | 13 | 13 | 4 | 5 | 4 | 6 |

The [first test](first.py) uses the doubled roots of the [earlier Cartan test](../h1/cartan.py). A record in [first.txt](first.txt) gives a shape in base 36, a family, the numbers of $H$ entries on two rows, then a permutation. Families $0,8,12,14$ use respectively no high factor or a symmetric adjoint trace. Family $88$ uses two such octics. The other binary families use the following forms, with each group polarized symmetrically.

* For $66$ take the trace of the product of the sixth powers in two adjoint factors with the square of the tensor Casimir. On an ordered root pair $r,s$ the weight is [the coefficient $n(r,s)$](../../../../type-i/exceptional/fourth.md#two-cartan-tests), omitting a common factor.
* For $77$ use two octics with their last slots paired. The weight is the root inner product.

These unprojected high factors are available because the colour comparison is onto through sixteen. Complete with metrics. At nineteen, when both $H$ counts vanish, take the alternating triple on an additional metric. Otherwise insert a bracket on the high factor. All $H$ entries in family $88$ are on the same octic. At eighteen use the given shape, and at nineteen remove its first column, leaving the spectator shape. Label each Young column by successive row numbers, starting the positions at zero down consecutive columns. Alternate each column independently and send the permuted entries in order to the unfilled positions of the two high rows and then to successive pairs for the metrics.

Here is why these two-$H$ tests are in the image of the first-bracket restriction. On the high factor, project first to an initial shape $\kappa$ and a spectator type $\rho$. A nonzero coefficient on two identical arguments requires $\kappa/\rho$ to be a horizontal pair. The high tensors used here have at most three rows. Add the first box of this pair to $\rho$ along any standard path. The intermediate diagram lies in $\rho+(1,1,1)$, padding $\rho$ by zeros, with a vertical pair remaining. Thus the [nonzero branching coefficients](../seventeen/mixed.md#bracket-insertion) give this two-$H$ restriction, up to a nonzero multiple, on the alternating root triple after one bracket. All choices of the bracket slot and argument permutations are allowed. The initial and spectator projections can be isolated before taking linear combinations by ordinary Schur splitting. On three label variables the resulting triple is a determinant factor. Tensoring the remaining spectator metrics and projecting to the desired type preserves it, since multiplication by the determinant adds one full column of three. This proves the claim for the recorded linear combinations as well.

For record $844$ use the $(8,4,2)$ test $U$ on two $H$ slots of the [mixed tetrahedron](../seventeen/mixed.md#two-cartan-tests), with one additional metric. Its projected spectator polynomial of type $(9,5,2)$ is
$$
 4 U(X,Y,Z)\,(X,Y)-(Y\cdot\partial_X U)(X,Y,Z)\,(X,X).
$$
Indeed $X\cdot\partial_Y$ on the derivative gives $4U$, the difference of the first two weights times $U$. The other raising operation kills both terms. These tests attain every first multiplicity in the table. A relation in the old model therefore has zero coefficients in the entire part with eighteen initial slots.

## Removing the orthogonal kernel

Restrict the remaining relation to $\mathfrak{so}_{16}$ and average over reflection. Lift the metric-free octic pair to
$$
 D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L,\qquad
 P=\ker(D\longrightarrow\operatorname{Sym}^2 C_8).
$$
Expand in formal products of cyclic skew traces as in the [one-vector comparison](../h1/README.md#removing-the-orthogonal-relations). The resulting element belongs to the kernel $K$ of evaluating the formal traces in dimension sixteen. Its total cyclic degree is at most sixteen. Indeed symmetric traces on Lie words have their indicated cyclic degrees, preserved by substitution, and the available initial slot counts are now at most sixteen.

At eighteen and nineteen the [orthogonal comparison](../kernel/README.md#the-comparison-complex) embeds $P$ and the diagonal descendants of the four three-odd-row generators at seventeen with last row at least three into $K$ as a direct sum. The latter descendants are counted in the fourth numeric column. Both summands have total cyclic degree at most sixteen, since a skew trace has even cyclic degree. The fifth numeric column gives independent tests on $K$ annihilating every product of total cyclic degree below eighteen. Their rank equals precisely the dimension left after removing those two summands. Thus our formal relation belongs to their direct sum.

On $P$ the formal map from the two octics is the orthogonal kernel embedding up to the nonzero square of the Pfaffian coefficient. Adjust the lift by an element of $P$ to remove that component. The remaining kernel terms have no projection to cyclic signatures $(8,8)$ and $(10,6)$. At seventeen such signatures would have just one bracket on a pair of symmetric powers and hence third row at most one. Substitution preserves the signatures. Nor can the mixed tetrahedron have either signature, since the initial type $(8,4,4)$ has three rows. All other products in degree sixteen carry a metric. The [two-block injection on $D$](../cyclic19/README.md) therefore forces the adjusted octic pair to vanish.

Next take the signature $(8,4,4)$. Of the remaining source terms only the mixed tetrahedron without metrics can contribute. Its initial projection onto these blocks has multiplicity one, by the horizontal strip rule for the final symmetric power. It is nonzero by the Cartan coefficient below. The joint tests in [spin.cpp](spin.cpp) separate the full $K$ from this projected tetrahedron on the four types where either a remaining kernel term or a tetrahedron occurs.

| Type | $K$ | Tetrahedron | Joint rank |
|---|---:|---:|---:|
| $(9,6,3)$ | 1 | 2 | 3 |
| $(13,5,1)$ | 12 | 0 | 12 |
| $(11,7,1)$ | 12 | 1 | 13 |
| $(10,6,3)$ | 13 | 6 | 19 |

In these joint tests the additional signatures of degree eighteen, $(8,8)$ and $(10,6)$ vanish on the remaining kernel terms and on the tetrahedron. Consequently the tests on $(8,4,4)$ alone separate the two remaining spaces. Both coefficients are zero.

The formal relation is now zero. Apply the [lower cyclic injections](../cyclic19/README.md) in descending total cyclic degree as in the [earlier projection argument](../h1/README.md#the-formal-cyclic-projections). At each degree take the fourteenth trace with metrics before $(10,4)$ with metrics, then the twelfth trace before $(6,6)$ with metrics, then single octics and pure metrics. The symmetric generators have nonzero leading single traces. The indicated Schur factors cannot contribute single traces at their starting degrees. The Schur signatures used for the injections have no metric blocks, so the symmetric algebra of external metric factors tensors freely with each projected image. The cyclic tests cover the internal shapes by branching. This proves the required injectivity.

## The tetrahedron coefficient

On commuting rotations take $X,Y,Z$ equal to one on disjoint sets of $x,y,z$ axes respectively and zero otherwise, averaging over reflection. Evaluate the [tetrahedron polynomial](../seventeen/mixed.md#the-polynomial) with doubled roots and omit the common $1/4$. In the even trace expansion a block on more than one of these arguments vanishes. The result is a polynomial in $x,y,z$ of separate degrees at most $4,2,2$ since the weights are $(8,4,4)$. Only the product of one pure trace on each argument contributes to $[xyz]$. The grid $0\le x\le4$, $0\le y,z\le2$ fits on eight axes. A zero coordinate gives zero. At total size below eight reflect in an unused axis, and at size eight average over the last sign. Applying the linear-coefficient weights $(-1)^{j-1}\binom{m}{j}/j$ at positive grid positions $j$ in degree $m$ gives $588$ modulo $1009$. Thus this three-block projection is nonzero.

## The spin tests

Each line of [spin.txt](spin.txt) gives the test, the letter shape, the multiplicities of the two spaces being tested, the required number of pivots, then the columns. Use base-36 digits. A pair $r,f$ before the slash specifies a block of length $r+f$ with $r$ even. The permutation after the slash allocates the positions in order to the blocks with the Young alternations used above.

For $f=0$ sum over all orders of the block. For $f>0$ keep its first $f+2$ positions in their prescribed cyclic order, inserting all other positions in all possible ways. On a raw trace this is the functional that treats the other $r-2$ entries as commuting scalars and reads the coefficient of the selected active cycle modulo signed reversal. If $f=0$ the corresponding symmetric functional is multiplied by $2r$ for the dihedral representatives on lengths at least three. A trace on fewer than $r$ symmetric Lie slots gives zero. For $f>0$ every passive entry must be a singleton since any bracket on a scalar vanishes. At most $r-2$ symmetric slots would then leave no place for the active entries. For $f=0$ any bracket vanishes. It follows that the tests with $\sum r=18$ annihilate lower degrees. The tests with $\sum r=16$ on terms of degree at most sixteen select exactly the specified cyclic signature.

On $K$ use the [signed matching test](../kernel/README.md#the-commuting-part-at-eighteen) at order $q-17$ for $q$ letters. In a cycle use the trace of the ordered product of symmetric matrices times $J\oplus tJ\oplus tJ$, where $J$ is the two-dimensional skew matrix with upper right entry one. Keep a fixed linear combination of the coefficients through $t^{q-17}$. These give elements of the dual test space supported on the lost matching shapes. Indeed every other paired shape has first row at most sixteen after sign transpose, so the Pfaffian vanishing order is at least $q-16$. Equivalently, by the matching pairing these rows test the displayed trace functionals against vectors in $K$. Distinct raw cycles modulo reversal and rotation are orthogonal in that pairing. Their squared norms agree when all lengths are at least three, since no index flip fixes such a cycle. The overall sign per cycle from the signed matching rule is constant on the three-block signature. On all other signatures the tetrahedron row is zero and a common nonzero column scaling is immaterial.

For the tetrahedron use the transpose of successive bracket substitutions. In an active cycle merge two successive active positions, retaining their order as a skew pair, and sum over all such choices at each step. In the insertion sum these positions must be adjacent before taking the bracket, leaving exactly the insertion sum on the shorter cycle. At the final merge of a triple the reverse order contributes with the opposite orientation and the bracket gives a second minus sign, hence a factor two. Each active block therefore gives a factor two, and each wholly passive block gives $2r$ as above. After $q-16$ merges each block is symmetric. The new labels at each step belong to a separate exterior square of the current label space. Arbitrary linear test values on these labels are allowed since the map starts with all choices of successive bracket insertions. In particular the integer selection of coordinates in the program need only respect skew symmetry.

Finally take three row variables, each with three coordinates, for the symmetric blocks of lengths $8,4,4$. The initial $(8,4,4)$ test is the fourth power of their determinant times the fourth power of a linear form on the first row. This is symmetric in the last two blocks and lies in the unique indicated type. Vary the linear form and the coordinates assigned to merged labels as in the program. Contract by multiplying each monomial coefficient by the factorials of its coordinate multiplicities, omitting only the common row factorials. These are tests on the image after diagonal adjoint coinvariants since each trace is cyclic. All joint ranks in the table are attained.

## Direct test at $(14,4,1)$

Use the [active matrix blocks](../support20/README.md#evaluation-and-replay) on nineteen letters. The [fixed columns](e41.txt) have $911$ ordinary products and $29$ pairs of marked traces. In the marked pairs the unmarked lengths are between seven and twelve. In the symmetric Lie expansion a marked slot can therefore lie only in degree two, eight or twelve. Two octics are covered by the earlier fourteen-letter comparison. An octic and a twelfth trace give two symmetric groups of seven and eleven slots before one further letter. All these two-row invariants belong to the [extended eighteen-letter model](../pairs18/README.md), and only the new $(13,5)$ can further contribute to $(14,4,1)$ besides the old terms. This is the [first-bracket character count](../tetra18/replay.log). Two degree-twelve factors cannot fit. All ordinary products and the terms with one marked quadratic are already included by symmetric invariant generation and Lie substitution. Thus the full rank $911+29=940$ is attained in a model with $939$ old copies and one new copy. This proves old-model injection here as well.

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. All arithmetic tests use $1009$ and give characteristic-zero lower bounds. The cited cyclic and tetrahedron checks have their own replays.
