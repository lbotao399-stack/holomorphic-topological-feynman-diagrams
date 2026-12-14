# Sharp simultaneous readings on graphs 181 and 182

[Tensor 181](directions181.md) · [Tensor 182](unit_182.md) ·
[Replay](pair_path.py) · [Exact field and label records](pair_path.json)

Choose a common set of original edge labels on both graphs.
Allow independent nonzero balanced charges on the two graphs.
At each charge pair take the combined span of their selected
first responses in the five formal channels
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.

**Six labels are necessary and sufficient over the reals or
the complex numbers.** Over every number field of odd degree
the same five labels suffice. With incidence padding on both
graphs, the exact minima are eight over the reals and the
complex numbers, and seven over the odd-degree fields.
The counts with padding below also give uniform guarantees for
arbitrary ordered words.

## Reducing two independent charges to one

Write $K_1,K_2$ for the bare rows in graph order. They are
independent. Write $Y$ for the sixteen-by-four matrix of first
rows on graph 182 modulo $K_1$, and $W$ for the sixteen-by-three
matrix modulo both bare rows. Their entries are rational linear
forms in the three independent charges on graph 182.

If a nonzero functional kills $K_1$ and the chosen rows on 182,
one can always choose a charge on 181 so the same functional
kills **all** its readings. Indeed take $t=0$ in
[the reflection normal form](directions181.md#a-normal-form-and-three-mixtures).
Modulo $K_1$ all responses are multiples of one vector depending
linearly on $a,b$. One homogeneous condition on this pair permits
a nonzero solution over the original field. Thus full column
rank of the selected rows of $Y$ at every direction is necessary.
It is sufficient whenever the chosen readings on graph 181
always span $K_1$.

With labels $0,1,3,4,7,12$ this latter condition holds even
over the algebraic closure. The fifteen maximal minors of $Y$
on these labels are a basis of ternary quartics. Thus the six
labels suffice. With labels $0,1,3,7,12$, graph 181 still
supplies $K_1$ and the five rows of $Y$ have one irreducible
degree-ten defect orbit as proved below. So these five work
over every odd-degree field. We leave the possible use of
four actual labels over the rationals open.

## Why every set of five fails over the reals

For each set, first take the rank after flattening each row
of $W$ into its nine coefficients. If this rank is at most
two, the selected matrix never has column rank three. At rank
three choose a basis. The determinant is a real ternary cubic,
which has a nontrivial real zero by oddness. At rank four use a
basis of four rows of $W$. At rank five return to the selected
five rows of $Y$. In each of these last two cases the relevant
matrix has one extra row, with three or four columns. A failure
for $W$ suffices since a functional on the smaller quotient
also annihilates $K_2$.

The row space of the flattened matrix determines the simultaneous
zero set of its maximal minors. Grouping the 4,368 sets by this
space gives the following exact counts. The last columns count
distinct spaces by number of real exceptional directions.

| Flattened rank of $W$ | Sets | Spaces tested | 2 real | 4 real | 6 real | 8 real |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8 | | | | | |
| 3 | 482 | | | | | |
| 4 | 2,611 | 25 | 19 | 5 | 1 | 0 |
| 5 | 1,267 | 156 | 55 | 89 | 11 | 1 |

In particular each of the 181 tested spaces has at least
two real exceptions. This gives the asserted lower bound
even without supplying any bare readings.

### Exact defect calculation

Let $d$ be the column count, three or four. At the first
charge coordinate zero, the $d+1$ maximal minors span the
binary forms of degree $d$. There are no projective zeros
there. Set the first coordinate to one and call the other
two coordinates $u,v$. Invert the same binary coefficient
matrix to replace each degree-$d$ monomial in $u,v$ by a
combination of monomials of degree below $d$. Use these
monomials of lower degree in decreasing total degree as the
basis of two multiplication tables.

The replay checks that the two tables commute and the first
has squarefree characteristic polynomial of degree
$d(d+1)/2$. Each eigenline of the first is then an eigenline
of the second. Its two eigenvalues give a common zero of
the minors. To see this, use rows for multiplication rules.
On a common eigenvector each monomial coordinate equals the
corresponding product of eigenvalues times the coordinate
for one, by induction on degree. That coordinate cannot
vanish. The remaining equations are exactly the degree-$d$
rules. Conversely each common zero gives its evaluation
vector. A real first eigenvalue has a real eigenline and
therefore a real second eigenvalue as well. Thus a single
Sturm count suffices.

For each polynomial the replay finds squarefree prime
reductions exhibiting a full cycle, a cycle fixing one letter
and transitive on the rest, and a single two-cycle with only
odd remaining cycles. This gives $S_6$ or $S_{10}$ by the
[cycle test](z5_end.md#joint-galois-group). Including the
[first defect orbit on graph 182 alone](unit_182.md),
the joint splitting group is
$$
                     S_6^{25}\times S_{10}^{157}.
$$
For this last statement the 182 primes recorded in the replay
give an invertible matrix over the two-element field, taking
entries one for nonsquare discriminants. Thus all sign
characters are independent. Induct on the number of factors.
Any nontrivial common Galois quotient between the last
symmetric group and the preceding product has a sign quotient,
since the only proper nontrivial normal subgroup in either
symmetric group is its alternating subgroup. Every quadratic
character of the product is a product of signs. A nontrivial
intersection would therefore contradict the discriminant test.

## Complete incidence-padded classification

Require that after deleting the selected labels, the four
source vertices lie in distinct components on each graph.
This is exactly [incidence padding](directions181.md#ordered-insertions).
Both bare rows are then available for every pair of charges.
Consequently the full-rank condition is equivalent to column
rank three of the selected $W$ for every direction.

If $n$ labels are selected and $c$ components remain on 182,
the flattened rank is $n+1-c$. Indeed the five independent
coefficient patterns in label space are conserved by incidence
after quotienting by $K_2$. They form the full cycle space
since this connected graph has sixteen edges and twelve
vertices. Restriction loses the cycle space on unselected
edges, of dimension $16-n-12+c$. This also proves that rank
five is equivalent to the complement being a forest.

Rank five works over every characteristic-zero field since
the maximal minors of the full $W$ span all ternary cubics.
Rank four gives one of seven sextic orbits, each irreducible
with real points by the same calculation, here checked again
by elimination. Hence rank four works over every odd-degree
field and fails over the reals. In each of the three rank-three
spaces the charge $(0,0,1,-1)$ on 182 gives a defect.
The table is exhaustive. The columns count subsets, including
every choice of labels separately.

| Labels | Rank 3 | Rank 4 | Rank 5 |
|---:|---:|---:|---:|
| 6 | 7 | 0 | 0 |
| 7 | 18 | 99 | 0 |
| 8 | 8 | 272 | 551 |
| 9 | 1 | 211 | 1,852 |
| 10 | 0 | 77 | 2,541 |
| 11 | 0 | 14 | 2,072 |
| 12 | 0 | 1 | 1,124 |
| 13 | 0 | 0 | 416 |
| 14 | 0 | 0 | 102 |
| 15 | 0 | 0 | 15 |
| 16 | 0 | 0 | 1 |

For example $0,1,5,9,11,13,15$ works over every odd-degree
field and $0,1,3,4,7,10,13,15$ works over all characteristic-zero
fields. At any positive word length choose one charge on each
graph and pad all other positions with the unit obtained by
conservation on the selected labels. This gives at least five
independent rows in the combined word span for arbitrary
independent lists of nonzero charges, allowing repeated labels.

~~~sh
python3 -B pair_path.py | cmp - pair_path.json
~~~
