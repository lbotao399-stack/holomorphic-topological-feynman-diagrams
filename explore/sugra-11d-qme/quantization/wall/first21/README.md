# First brackets on twenty initial slots

In the [smaller model](../minimal/) with [metric multiples of the mixed tetrahedron omitted](../first19/), take a relation on the [scalar transport support](../shear8.md) at twenty-one letters. Its entire part with twenty initial slots vanishes. This conclusion concerns **754 copies on 29 ordinary types**. Lower initial slot counts require separate tests.

Use the [root triple](../first19/README.md#root-triple) with eighteen Cartan spectators perpendicular to $H=e_7-e_8$. A term with two or more brackets leaves at most one root-algebra input and hence vanishes. There is no product starting at twenty-one on this support. Its only candidate, $M_{(5,5,5)}$ times three metrics, has third row at least five, whereas the [support check](check.py) gives third row at most two. Here $M_\lambda=(S_\lambda L)_L$ for free Lie $L$. The same row bound excludes two substitutions into this factor times two metrics, since each substitution removes one box before adjoining a vertical pair. The two relation images start no higher than eighteen initial slots.

The character count gives the first bracket of a high factor times unbracketed metrics, plus that factor times one bracketed metric and the remaining unbracketed metrics. This uses the [first diagonal action](../action/) for the nonsymmetric generators and the [cyclic character](../kernel/characters.py) for single traces. A first bracket on a metric has the alternating three-letter type. The three new Schur factors at eighteen have no metric multiples in this model.

Follow the [nineteen-letter test](../first19/README.md#the-remaining-products). Complete to twenty initial slots with metrics. Keep families $0,8,12,14,66,77,88$ and use $18,20$ for single symmetric adjoint traces of the indicated lengths. Family $812$ is the product of the octic and twelfth traces. The alternating triple must be on one factor. The first two entries in each permutation are the bracket pair. Entry $0$ or $1$ before the permutation places the bracket in the first or second high row, while $2$ places it in a metric with the third permuted input. Fill the other high slots in row order and then the remaining metrics.

For family $153$ use exactly the [binary projection](../pairs18/) $G_3$ of the octic and twelfth trace with their marked slots paired. The first row has fifteen slots and the second three. With $i$ of the latter among the seven octic arguments, assign $7-i$ of the first row to that octic as well. Sum over all assignments with coefficient
$$
 \frac{(-1)^i\binom3i}{\binom{15}{7-i}\binom3i},
 \qquad 0\le i\le 3 .
$$
The numerator is the binomial in $G_3$ and the denominator polarizes its two symmetric rows separately. This projection avoids introducing metric multiples of the later binary generators. The two root-algebra positions, including the bracket, are both evaluated at $H$ before polarization. The [calculation](first.cpp) groups equal labels by multiplicity, including these two positions.

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17. Each [record](columns.txt) gives the ordinary shape, multiplicity and fixed columns in the same base-36 convention. The [ranks](replay.log) modulo $1009$ attain all multiplicities.
