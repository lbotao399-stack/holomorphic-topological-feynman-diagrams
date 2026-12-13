# Every allowed square minor at a physical source assignment

Take the [555 original rows](../kernels.json). Only on the 22 vanishing
rows make the [single balanced unit shifts](README.md). Keep the graph
order and use the four coefficients of
$1,\zeta(3),\zeta(5),\zeta(7)$ in that order.
The number of allowed initial columns on each row is one plus the
minimum number of sourced stars from the [transfer theorem](../transfer.md).

**Result.** Select any equally many rows and columns. Count the allowed
entries in the selected columns of each selected row, then sort the
counts in increasing order. The corresponding determinant is nonzero
if and only if the count in position $i$ is at least $i$, starting at
one. This concerns the explicit rational coefficient matrix. It uses
no independence assertion for odd zeta values.

| Order | Nonzero minors over all choices of columns |
|---:|---:|
| 1 | 1,292 |
| 2 | 395,769 |
| 3 | 38,638,716 |
| 4 | 1,059,721,980 |
| Total | 1,098,757,757 |

In particular each of the **1,059,721,980** admissible four-graph sets
generates the full rational span of the four periods. Each of the 22
changes is needed to obtain a table with no vanishing rows if one
counts changes by graph. The table with these shifts has distinct
absolute values, certified by the [same rational enclosure](../separation.md)
as for the historical inputs.

## Certificate by elimination

The allowed columns are nested initial segments, even after restricting
to a subset of columns. A failed count at position $i$ confines the first
$i$ rows to at most $i-1$ columns, forcing zero. For sufficiency the
[check](minors.py) reduces all fractions modulo $2^{61}-1$. Every
denominator used in the calculation is a unit, verified by modular
inversion. The test uses only arithmetic in this ring and inversions of
units. A determinant nonzero there is nonzero over the rationals.

Check every entry against its predicted support, then visit the subsets
of columns in increasing order of size. In what follows ignore rows whose
restricted width is zero. For two columns a row of width one is on the
first axis. For every row of width at least two, normalize its coordinates
to $(x,1)$ and check that all such $x$ are different. Also check that
each width-one row has nonzero first coordinate and zero second coordinate.

For three columns choose any full-width row $(a,b,c)$. Eliminate the
last column from every other row $(x,y,z)$, retaining
$(cx-az,cy-bz)$. Apply the two-column test with the same width-one
exception. Every admissible triple contains such a pivot and its two
other rows have widths at least one and two in sorted order.

For four columns, exactly one full-width row allows expansion along the
last column. The leading three-column case has already passed. Otherwise
choose any pair of full-width rows. Their last two columns have nonzero
determinant by the two-column test on those columns. Denote their first
and last two-column blocks by $A$ and $B$. For other rows written as
two pairs $(v,w)$ retain
$$
\det(B)v-w\operatorname{adj}(B) A.
$$
The determinant of two retained pairs equals the original four-row
determinant times $\det(B)$ up to sign, by block elimination. Every
admissible quadruple in this case reduces to an allowed pair. The test
checks all possible pivot pairs, so the large count needs no sampling.
For each column set, the count sums the product of binomial coefficients
choosing the required row multiplicities from each width class over all
admissible sorted width lists.

## Physical currents and deformations

For each row the [receipt](minors.json) gives one or two unchanged
bivalent vertices covering the three coordinates. For each requested
index in any finite ordered list, pick a listed vertex with nonzero
injection in that coordinate. Sum over its two incident edges with
outgoing sign positive and incoming sign negative. By current
conservation, multiplying these identities before integration recovers
the bare integral times the product of the selected injections. This
product is a nonzero rational number. Hence for any admissible quartet
and prescribed list of indices, varying the edge words with repetitions
already generates the entire four-period span. The upper inclusion is
the transfer theorem. Analogous statements for fewer columns follow
when all row supports are contained in the selected columns. An
arbitrary nonleading minor on its own establishes a statement about
coefficients only.

Now replace the 22 unit shifts by the same rational parameter $t$ in
their respective directions. For each shifted row use the polynomial
representatives obtained by interpolation at $0,1,2,3,4,5$ as in the
[degree-five argument](README.md), taking the recorded coefficients
at one and zero coefficients at zero. If $m$ rows of an admissible
minor are shifted, dividing its determinant by $t^m$ gives a polynomial
of degree at most $4m$ nonzero at one. In particular each admissible
quartet still gives the stated physical span at every fixed current
order outside zero and at most $4m$ further rational parameters.
The exceptional set here may depend on the quartet. The same unit
parameter works for all quartets simultaneously.

Run from this directory after checking the historical and shifted
integrations.

~~~sh
python -B minors.py | diff - minors.json
~~~
