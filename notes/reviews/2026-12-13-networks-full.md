# One common triple of integral source matrices at each finite order

[Network theorem](../../explore/circuit-general/six-loop-three-dimensions/general/networks/README.md) ·
[Initial nine interpolations](2026-12-13-networks.md) ·
[Full replay](2026-12-13-networks-full.py) ·
[Cycle program](2026-12-13-networks-full.cpp) ·
[Receipt](2026-12-13-networks-full.json)

## Simultaneous general position

Fix any one marked subdivision and admissible replacement from the
network theorem. Let $r$ be the number of added loops, $E$ the number
of replacement edges and $V=14+2r$ the total number of vertices.
For every integer $N\ge0$ there exist **three common balanced integer
source matrices** such that all their vertex triples are independent
and for each word of length at most $N$ on the replacement the three
values span
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
All free entries in all three matrices can be taken between 1 and
$$
 1+(V-2)^2+(6+r)\binom{3E+N}{N}+E\binom{3E+N}{N-1}
 \tag{1}
$$
inclusive. Use zero for the final binomial coefficient at $N=0$.
Only the balancing vertex uses negative entries.

**Proof.** Fix a rational basis of the actual span of real periods
and let $d\le3$ be its size. For any one word the value is a
polynomial in the source entries. Every coefficient lies in that
span because it can be recovered by rational interpolation at
balanced rational assignments. Thus the coordinates in the chosen
basis are rational polynomials. This uses no arithmetic independence
assumption on $\zeta(5)$.

For each word the network theorem gives $d$ rational assignments
whose values are independent. Consequently the determinant of the
$d$ coordinate rows evaluated on the first $d$ variable source
matrices is a nonzero polynomial. Take one such factor for each
commutative monomial in the $3E$ possible insertions, up to degree
$N$. Different orders of the same product use the same factor.
Also include the determinants of all triples of vertex rows in
each of the three matrices. Each triple determinant is nonzero
as a polynomial since a fourth vertex can absorb the balancing
charge. Their entire product with the word factors is nonzero.

A free entry affects its own row and the balancing row of one
matrix, in a single column. Hence its degree in any triple
determinant is at most one, and only
$\binom V3-\binom{V-2}3=(V-2)^2$ triples involve either row.
For a word with $i$ marks in this component its degree in the
corresponding determinant is at most $6+r+i$. Indeed each
component contributes $6+r$ rows to the current volume, each
linear in the sources of that component. The marks are also
linear. Only one row of the determinant of period coordinates
depends on the chosen matrix.

The number of monomials of degree at most $N$ is
$\binom{3E+N}{N}$. For any one of the $3E$ variables the sum
of its exponents over all these monomials is
$$
 \sum_{j=1}^N\binom{3E+N-j}{N-j}=\binom{3E+N}{N-1}
$$
by counting monomials divisible by its $j$th power. Exactly $E$
variables use the chosen component. This proves the individual
degree bound given by (1) minus one. Successive univariate
interpolation shows the product cannot vanish throughout the
indicated grid. Any nonzero value gives the common matrices.

## All replacements with a fixed number of added loops

One can even choose the three matrices simultaneously for the
whole family with $r$ fixed. Choose one vertex numbering for
each representative on $V$ vertices, with the same balancing
label. For each chain length $L=1,2,3$ the numbers of marked
types are $(c_1,c_2,c_3)=(151,175,111)$. For $E=3r+L$ the
number of ordered expressions at that length is
$c_L\binom{2E-2}{E-1}/E$ including the parent choice. Repetitions
of a graph cause no difficulty. Use the same product proof with
all expression and word factors and just one set of triple factors.
The resulting common upper bound for the free entries is
$$
 1+(V-2)^2+\sum_{L=1}^3 c_L\frac{\binom{2E-2}{E-1}}{E}
 \left[(6+r)\binom{3E+N}{N}+E\binom{3E+N}{N-1}\right],
 \qquad E=3r+L\text{ in each summand}.
$$
For one added loop and words through length one, the three expression
counts are $755,2450,4662$. Individually the three bounds are
$292,314,336$ according to the replacement length. The common bound is
$$
 1+196+755\cdot95+2450\cdot117+4662\cdot139=1006590.
$$
These are finite existence bounds. The calculation does not select
a particular point of the grid. At other labellings carry along the
corresponding permutation of the source rows.

## Arithmetic

The independent interpolation now covers all 437 marked types.
It uses the [earlier cycle solver](2026-12-13-k5-three.cpp) with
the two unit conductances and the [nine-case checks](2026-12-13-networks.md).
The 428 additional cases use one process to share the exact scalar
table and the lower set. The program resets the fixed source columns
and elimination matrices at every new length vector. The three
polynomials per type give 207,903,624 tested residue positions,
with all case digests matching. Contraction with the 136,940 rows
of the level-nine table gives 3,933 matching channel residues and
all 437 nonzero determinants. The previous nine checks are read from
their independent receipt. Rebuild that receipt first for a fresh
replay of all cases.

The [receipt](2026-12-13-networks-full.json) summarizes the cases
in the order of the [marked table](../../explore/circuit-general/six-loop-three-dimensions/general/networks/marked.json).
It includes separate hashes of the ordered polynomial digests,
channel matrices and determinants. For $0\le r\le3$ and $0\le N\le4$
the code also checks the expression counts by ordered binary splitting
and the degree bound by summing the three component multiplicities.

From this directory run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-networks.py | cmp - 2026-12-13-networks.json
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-networks-full.py | cmp - 2026-12-13-networks-full.json
~~~

For a resumable run, pass a checkpoint directory as the single
argument to the second script. Without that argument it starts
with a fresh temporary directory. The extended replay and common
source bound are part of the same result on a single designated
replacement per graph.
