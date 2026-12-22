# Twenty gauge letters in the scalar comparison

At twenty letters the ordinary colour evaluation is an isomorphism on the following fifteen types, given by successive row lengths in base 36.
```
k j1 i2 i11 h3 h21 h111 g31 g22 g211 g1111 f311 f221 f2111 f11111
```
The multiplicity at $(18,1,1)$ is zero. The [rank calculation](replay.log) finds all $7244$ copies on the other fourteen types. Consequently a strictly transport-invariant scalar with this support lifts uniquely, type by type, to the model below. This also applies after subtracting earlier lifts if the remaining scalar is strictly invariant. It does not address cohomology with vector slots.

## Comparison model

Keep the [previous model](../support/README.md), adding the cyclic factor $C_{20}$ evaluated by a degree-twenty Chevalley generator and the product $C_8 C_{12}$. Here $L$ is the free Lie algebra on ordinary colour letters, $C_k=(\operatorname{Sym}^k L)_L$ and $M_\lambda=(S_\lambda L)_L$ are the diagonal adjoint coinvariants. The cyclic factors have degrees $2,8,12,14,18,20$. Include the earlier Schur factors of shapes $(6,6),(10,4),(5,5,5),(8,4,4),(15,3)$ with their allowed metric products.

The first row of each listed type has length at least fifteen. Inserting Lie words and multiplying by metrics increases the first row by at most the number of additional letters, as in the previous comparison. Hence only $(10,4)$ and $(15,3)$ contribute among the Schur factors. In particular $C_8 M_{(6,6)}$ has first row at most fourteen. Two Schur factors cannot fit. Descendants of the $(7,5,5)$ relation have first row at most ten.

The [diagonal action](../action/README.md) is injective through nineteen for $(10,4)$ and through excess two for $(15,3)$. At twenty the [character program](verify20.py) checks that all fifteen types lie in the earlier order-seven scalar test set on which the action for $(10,4)$ was also proved injective. Thus the Schur characters here are $(1-p_1)s_\lambda[L]$, with $p_1$ marking one letter. Use the cyclic characters with all Möbius divisors through twenty and the trivial multiplicity in the Adams characters of the $E_8$ adjoint as in the previous comparison. On every listed type the source and target counts agree.

## Columns in the image

Ordinary columns are products of ordered adjoint traces. Expand by the Poincaré–Birkhoff–Witt theorem into symmetric invariant polynomials on Lie words. Chevalley generation puts each resulting term in the model.

In a marked column pair the last slots of two traces using the inverse invariant form. Their unmarked lengths $a,b$ satisfy $7\le b\le a\le13$. Additional traces remain ordinary. Invariance moves brackets off the marked input in each symmetric term. The factor containing that input can have degree $2,8,12,14$. A degree-fourteen factor requires $a=13$ and the fully symmetric term of that trace. The [rank program](rank.cpp) checks that at least two of the thirteen positions belong to a common Young column. Alternation kills that term.

A marked quadratic factor just substitutes a Lie word. A pair of octics gives a fourteen-letter invariant already in the model by the [lower comparison](../sixteen/README.md). Two degree-twelve factors cannot fit. It remains to treat a marked octic paired with a marked degree-twelve factor. Before further substitutions this invariant is symmetric in groups of seven and eleven letters. The only possible initial types are $(18-j,j)$ for $0\le j\le7$.

* For $0\le j\le3$ use the [eighteen-letter scalar comparison](../support/README.md). At $j=4$ use the [one-vector injection](../h1/README.md) on $(14,4)$ and equality of both multiplicities to $143$, checked here.
* For $j=5$ any invariant of that type induces a map from $M_{(13,5)}$ by diagonal invariance. Even allowing metric products, this module contributes zero to the fifteen types, by the [character calculation](verify20.py) and the excess-two action bound.
* For $j\ge6$ the final first row has length at most fourteen.

This proves inclusion of all columns without assuming a comparison on arbitrary eighteen-letter types.

## Evaluation and replay

Use the [verified realization](../support/README.md#exact-realization-and-replay)
$$
 \mathfrak e_8=\mathfrak{sl}_9\oplus\Lambda^3\mathbb C^9\oplus(\Lambda^3\mathbb C^9)^*.
$$
External labels are traceless matrices. The first is diagonal, the others have off-diagonal entries only among axes one through five. The matrix action on endomorphisms has a harmless central line. It splits into blocks of sizes $1,5,25$ by fixing the positions and labels of indices on the last four axes. The corresponding exterior blocks have sizes $1,5,10$. The dual exterior contribution is obtained by reversing the trace with sign $(-1)^m$ for total length $m$, counting a marked input.

A single marked insertion in either exterior degree has zero trace by the $\mathbb Z/3$ grading. An off-diagonal matrix unit meeting an inactive axis changes blocks and also has zero trace. On diagonal inputs extend the exterior action to arbitrary matrices and subtract the scalar projection in the pairing. For the two arrays of marked evaluations on matrix units, viewed as matrices $A,B$, this gives
$$
 \operatorname{tr}(AB)-\tfrac19\operatorname{tr}(A)\operatorname{tr}(B).
$$

Each row of [columns.txt](columns.txt) gives the shape, ordinary count and marked count, followed by the ordinary columns and then the marked ones. Digits before each slash are lengths, with the first two lengths marked when applicable. The permutation after it orders positions numbered from zero down consecutive Young columns. The [trace code](../support/traces.h) puts row labels in the positions and alternates within each Young column.

Arithmetic is modulo $1009$. A block trace sums at most $25^2$ products of residues, a matrix entry at most $25$. A marked coordinate accumulates at most $(81+2\cdot84)1008^2$ in absolute value since each matrix-unit action has at most one replacement per exterior basis vector and at most eighteen in the endomorphism block. These bounds fit in signed 32 bits. The paired and alternating sums use 64 bits. Each pivot gives a characteristic-zero lower bound. No density assumption on the restricted inputs is needed.

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17.
