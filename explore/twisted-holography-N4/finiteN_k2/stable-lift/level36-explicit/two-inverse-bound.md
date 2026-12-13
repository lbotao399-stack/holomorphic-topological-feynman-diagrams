# A termwise determinant bound for the second and third columns

**Result.** At physical rank two and three auxiliary flavours, the given
level-36 first column extends through columns two and three in the
one-sided word algebra with **at most two inverse empty-meson entries
per term**. Thus multiplication by the determinant vacuum clears each
denominator separately. The second column can be obtained from four
active paths and then local equations on three and two paths. The third
column requires at most five active paths. The construction permits the
[fifteen already expanded blocks](second-column.md) to be kept unchanged.

This is a support bound and a terminating construction. The other
twenty-five second-column blocks and the third column have no expanded
archive here. The full lift at this auxiliary flavour number was already
known to exist by the [general comparison](../../determinant-sector/general-flavour-endpoint/recovered_comparison.md).
The new bound concerns representatives before cancellation of inverse
entries.

## The labelled endpoint calculation

Use the [one-sided permutation differential](../README.md) on distinct
even slots, with the determinant vacuum understood. The marks are
ordinary edges \(x\), inverse connections \(y\) and antifield connections
\(h\). An active edge carries \(h\) or \(y\).
Write \(d_x\) for the term changing one \(h\) to \(x\), and \(d_y\) for
the term changing one \(h\) to \(y\). These are the two parts of the
original differential. They square to zero and anticommute. The signs
are the ordered antifield signs. In particular all computations through
the two-inverse bound can be done in the formal diagram algebra, without
relying on any extra finite-flavour relations.

Fix the active row and column sets. The \(d_y\) calculation then involves
only the permutations of those sets and the choice of which rows carry
\(h\). On \(n\) active paths with \(j\) antifields this space has dimension
\(n!\binom nj\). The following are the exact incoming and outgoing ranks
at **two** inverse marks, where \(n=j+2\).

| Antifields | Active paths | Incoming rank | Dimension | Outgoing rank | Cohomology dimension |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 12 | 18 | 5 | 1 |
| 2 | 4 | 72 | 144 | 66 | 6 |
| 3 | 5 | 480 | 1,200 | 692 | 28 |

At zero inverse marks the map is injective for one through three
antifields, with ranks 1, 2 and 6. At one inverse mark the incoming and
outgoing ranks at those same three antifield numbers are respectively
\((2,2),(6,12),(24,72)\), summing to dimensions 4, 18 and 96.
These ranks refer to the actual permutation matrices at \(N=2,k=3\).
[Exact matrices and elimination](linear_strand.py) · [Receipt](linear-strand.json)

Order the chosen active rows and active columns independently. A change
of either order multiplies both the signed coefficient and its matching
minor by the same sign. For one antifield and two inverse marks,
taking the signed sum over target
permutations annihilates every incoming boundary. It gives six on the
alternating \(hyy\) cycle and hence identifies its one-dimensional
cohomology. Closing the three paths by the alternating sum of the six
possible wirings defines the ordinary three-row minor map on this
cohomology. To check the normalization, the first-column primitive
\(\tfrac13\operatorname{Alt}(hxx)-\tfrac16\operatorname{Alt}(yhx)
+\tfrac1{30}\operatorname{Alt}(yyh)\) has signed sum \(6/30=1/5\)
on its highest part. Its full endpoint is the three-row minor. Thus a
signed coefficient one corresponds to five times this primitive. A common
nonzero scalar of five has no effect on the kernel of the minor map.

## Why the labelled maps generate all the relations needed here

Use a polynomial ring over the rationals with one independent variable
\(x_{ij}\) for each ordinary edge from row \(i\) to column \(j\).
In the multilinear degree every slot occurs once as a row and once as a
column. Ordinary edges outside a specified set of active rows and columns
supply monomial coefficients. Since \(d_x\) anticommutes with \(d_y\),
it acts on the three cohomology spaces in the table. Each such action
converts an active edge into one polynomial variable.

For four labelled paths the source of the minor map in degree four has
sixteen products, one for each choice of a row and column for the single
ordinary edge. Their full permutation images have rank ten. Alternating
four paths with two fixed antifield rows, or with two fixed antifield
columns and their orientation sign, gives six independent relations by
taking the pairs \((0,1),(0,2),(0,3)\) in both families.
Each is a \(d_y\)-cycle and its \(d_x\) image has zero minor map.
The induced linear map has rank six. This computation keeps the diagonal
variables. For five labelled paths the induced \(d_x\) has rank 28.
The script computes its image for each exact \(d_y\)-cycle, separates the
ordinary edge, and reduces each remaining four-path coefficient by actual
incoming boundaries. Its next image vanishes by \(d_x^2=0\).

For the global generation assertion use
[Raicu and Weyman, equations (1.4), (1.6) and Theorem 3.1](https://arxiv.org/pdf/1411.0151)
for the ideal of three-row minors of a generic matrix. With rectangle
parameters \((a,b)=(3,1)\), every summand with \(q\ge1\) starts at
homological degree \(q^2+2q\ge3\) in the resolution of the ideal.
At homological degrees one and two the only generators therefore have
internal degrees four and five. The corresponding pairs of partitions
for the row and column representations, and their dimensions in a
fixed multilinear weight, are

| Internal degree | Partitions | Multiplicity in that weight |
|---:|---|---:|
| 4 | \((2,1,1),(1,1,1,1)\) and the reversed pair | \(3+3=6\) |
| 5 | \((3,1,1),(1,1,1,1,1)\) and the reversed pair | \(6+6=12\) |
| 5 | \((2,1,1,1),(2,1,1,1)\) | \(4\cdot4=16\) |

Indeed at degree one one box is attached on the right or below the
three-row column. At degree two the possibilities are two boxes on the
right, two below, or one of each. The hook-length formula gives the
displayed multilinear dimensions. Only squarefree row and column weights
can contribute to a squarefree total weight. These dimensions apply
to the rational matrices because extension of scalars preserves rank.
Passing from the ideal resolution to the quotient resolution shifts
the displayed homological degrees up by one. All choices of the distinct
row and column sets are obtained by relabelling the computed maps.
Consequently the six independent four-path images generate the first
relations and, in this basis of first relations, the 28 independent
five-path images generate the next relations. This proves exactness
at the three- and four-path terms in every required multilinear degree.

## Centred matrices and repeated letters

Centring requires \(x_{ii}=0\) for a closed ordinary singleton. Here is
why this specialization retains the exactness just used. It suffices to
argue on balanced squarefree degrees, where the sets of row and column
labels coincide. At each step multiplication by \(x_{ii}\) on the
rank-two quotient in the degree omitting \(i\) has a left inverse.
View an ordinary monomial in the larger degree as a permutation of the
slots, and replace the matrix in slot \(i\) by the identity divided by
two. A singleton with that label is deleted with factor one, and a
non-singleton deletes the label with factor one half.

This rule descends to the minor quotient. A coefficient monomial times
a three-row minor consists of spectator cycles and three paths closed
by an alternating sum. Deletion in a spectator or a non-singleton path
again gives such a relation. For a whole path consisting of the deleted
slot the alternating closure vanishes formally. With the identity as
that path and two other paths \(B,C\), the result before dividing by two is

\[
2\operatorname{Tr}B\operatorname{Tr}C
-2\operatorname{Tr}B\operatorname{Tr}C
-2\operatorname{Tr}(BC)+2\operatorname{Tr}(BC)=0 .
\]

Previously imposed diagonal relations survive deletion at a different
slot. Thus the left inverse persists after each earlier specialization.
For a free resolution of the rank quotient, the short exact sequence
given by multiplication by the next diagonal variable compares just
these two balanced squarefree degrees. Its homology sequence preserves
positive-degree exactness, since multiplication on degree-zero homology
is injective. Induction over the diagonal variables proves the desired
claim. This argument needs no regularity assertion in other multidegrees.

Finally take the signed simultaneous relabellings of repeated physical
letters, using their exterior signs. Over the rationals a preimage of a
signed invariant can be averaged with these signs. This preserves
exactness, gives the original trace-word signs after identifying equal
letters, and retains every nonempty meson.

## The actual two steps

The first residual \(-Q C_1\) is closed under the endpoint operator by
the first equation and \(Q^2=0\). Its two-inverse piece is a
\(d_y\)-cycle. The [all-block replay](second_obstruction.py) reads the
2,773,396 archived records, checks their byte and ordered hashes, and
retains every one of the 1,376,388 two-inverse records. The signed
three-path sums have 226,511 nonzero coefficients. The alternating
closure leaves **zero coefficients in each of the forty blocks**, with
only literal centred singleton traces removed.
[Full inventory](second-obstruction.json)

Exactness therefore supplies four-path cycles whose \(d_x\) images
account for the signed sums. Subtract their full endpoints. At two
inverse marks the remainder is now a \(d_y\)-boundary, so subtract the
full endpoint of a preimage with one inverse mark. Repeat at one inverse
mark using the exactness in the table's lower degrees. At zero inverse
marks injectivity leaves no residual. This yields \(C_2\).

For \(-Q C_2\), closure gives the same \(d_y\)-cycle condition at two
inverse marks. Its \(d_x\) image is the negative \(d_y\) image of the
one-inverse part. Its four-path class therefore belongs to the kernel of
the induced linear map. Exactness now supplies five-path cycles. The
same two descending subtractions and final injectivity give \(C_3\).
All operations preserve the physical multiset during the endpoint solve.
This allows independent choices in the solved second-column blocks.

At the following step the cited resolution has a new generator at
homological degree three of the ideal, with internal degree eight.
The present argument does not determine its coefficient on the
physical residual or extend the two-inverse bound through that step.
The [next calculation](fourth-column.md) evaluates the labelled cubic
map at two flavour numbers and constructs a regular fourth column at
four flavours.

Run `python linear_strand.py` and `python second_obstruction.py` here
to reproduce the respective JSON receipts. The all-block test checks
the signed obstruction, separately from the direct full endpoint replay
in `second_column.py`.
