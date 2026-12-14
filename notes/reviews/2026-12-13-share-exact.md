# Independent checks on the full share-coefficient method

[Calculation](../../explore/circuit-general/bulk3-angular/share_exact.py) ·
[Replay](2026-12-13-share-exact.py) · [Receipt](2026-12-13-share-exact.json)

I checked the change of variables, the integer elimination and the
packed quotient test. For graph 116 a separate full polynomial
calculation in ordinary shares gives a $642\times360$ coefficient
matrix of **rank 65**, agreeing with the sparse calculation and the
[spoke proof](2026-12-13-current-stars.md). This is an independent
control on the method. It uses one small graph in addition to the
[410 independent lower bounds](2026-12-13-share-ranks.md).

## Resistance variables and the binomial factors

Write the two segment lengths of a singly marked chain as
$R s,R(1-s)$, with total resistance $R$ and ordinary share $s$.
The determinant program instead uses $r x,r$.
For segment exponents $a,d-a$ the monomial in its output is
$r^d x^a$. Both exponents can be recovered, and grouping by the
powers of the twelve length variables groups precisely by the
ordinary total-length powers. To recover their coefficient
polynomials in $s$ one must keep the degree $d$ of each group.
Use the linear bijection on polynomials of degree at most four
$$
 p(s)\longmapsto (1+x)^4p\left(\frac{x}{1+x}\right).
$$
Its inverse takes $q(x)$ to $(1-s)^4q(s/(1-s))$.
Thus the ordinary coefficient $s^a(1-s)^{d-a}$ must enter the
comparison as $x^a(1+x)^{4-d}$. Applying this map on each of
the four chains preserves the span. In positive lengths the
range of total resistances is open, so the rank of the coefficient
rows is the rank of the family of polynomials in the shares.

There are $15$ pairs $0\le a\le d\le4$ per chain. The replay
checks all $15^4=50625$ choices by labelling the $4-d$ factors
on each chain and counting subsets of each cardinality. There are
$57^4=10556001$ labelled choices in total and $35^4=1500625$
nonzero resulting entries. The largest one-coordinate exponent is
four, so encoding the exponents in base five introduces no overlap.

## Exact zero test after sparse elimination

The sparse elimination chooses the largest nonzero index of each
row. Division by a signed greatest common divisor rescales that
row by a nonzero rational. Clearing an existing pivot replaces the
new row by a nonzero multiple of itself plus a multiple of the old
one. Distinct largest indices certify independence.

For a stored row with pivot $i$, express its coordinate unit $e_i$
modulo that row as a combination of earlier units,
$$
 e_i=-\sum_{j<i}\frac{a_j}{a_i}e_j .
$$
Here the $a_j$ are its integer entries. Recursion in ascending
order leaves the unpivoted coordinate units as a free basis of the
quotient. Clear one common denominator over all expressions.
Let $H$ be the maximum absolute integer coefficient after this
clearing, with a minimum of one. Let $b$ be the number of bits
of $H$ and set $B=2^{b+43}$. Coordinate $k$ of the free basis
is represented by $B^k$.

An input group after content removal has absolute coefficient sum
below $2^{27}$, checked on the entire final pass. The lift above
multiplies this sum by at most $2^{4\cdot4}=2^{16}$. Therefore each
integer coordinate $c_k$ of the resulting quotient vector satisfies
$$
 |c_k|< H\,2^{43}<B .
$$
If the packed integer $\sum_k c_k B^k$ is zero, then $B$ divides
$c_0$. The strict bound forces $c_0=0$, and division by $B$
continues the argument. This applies to signed coefficients. Thus
the final complete scan certifies containment in the supplied span.
Intermediate decisions about which rows to try first do not enter
that conclusion.

For a separate check I used a triangular five-relation system on
all 625 coordinates and read its quotient by dense rational row
reduction with reversed slot order. The common denominator is
15,015 and the maximum cleared coefficient is 223,015. All 625
individual coordinates agree with the 61-bit spacing used by the
solver. The five relations have zero residue. Subtracting any
of the 620 free units from each relation gives 3,100 nonzero
residues of the prescribed sign. The check also uses a negative
row of absolute mass $2^{27}-1$ followed by a lift of mass $2^{16}$.

## Full graph 116

The replay uses the existing
[current determinant](../../explore/nonSP/verify/k4_periods/README.md#a-linear-determinant-for-the-current-numerator).
One evaluation uses the solver's ratio variables and complementary
minors. The other starts with $Rs,R(1-s)$ on every marked chain,
reverses the order of the chains and uses the
[full subset expansion](../../explore/circuit-general/bulk3-star/minor.py).
I recovered all 60,511 original monomials of degree 24 from the
ratio output and matched their ordered digest against the
[bare archive](../../explore/circuit-general/bulk3-angular/path_bare.json).
For each group I expanded the ordinary segment powers directly.
The 454,535 nonzero ordinary monomials agree coefficient by
coefficient with the second calculation. All 25,535 groups
also agree with the normalized groups in the solver.

After removing each ordinary row's signed integer content and
duplicates, there remain 642 rows on 360 occupied share monomials.
Their integer matrix has rank 65. The sparse quotient separately
has 65 pivots, maximum original normalized mass 59, and every
group has zero packed residue.

As a check independent of the common polynomial determinant,
I differentiated the [grounded potentials](2026-12-13-share-ranks.md)
on two fixed sets of twelve positive lengths. If $\Psi$ is the sum
of products off a spanning tree, the conversion from the ordinary
numerator to that determinant multiplies by
$$
 \frac{\prod_e R_e\,\prod_{j=0}^3 R_{e_j}}{\Psi^8}
$$
up to orientation. Each mark on $e_j$ supplies one additional
length factor from changing the two segments to a total and a
share. Each of the two tensor grids uses five distinct values
$-2,-1,0,1,2$ per share. Both sides are polynomial of degree at
most four per variable, since the grounded solve uses only the
fixed total lengths. The values outside the ordered open intervals
are evaluations of these polynomials. All 1,250 comparisons pass,
including 896 nonzero values with a common orientation sign of
$-1$.

Run from this directory.

~~~sh
python3 -B 2026-12-13-share-exact.py | cmp - 2026-12-13-share-exact.json
~~~
