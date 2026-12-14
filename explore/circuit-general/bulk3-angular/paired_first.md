# The reciprocal paired calculation and its three source characters on graph 173

[Original tensor](current_173.json) · [Scalar and angular driver](paired_first.py) ·
[Support test](directions173.py) · [Exact support counts](directions173.json)

Take the balanced source at vertices $8,9,10,11$ to be
$$
 (a+b+c,a-b-c,-a+b-c,-a-b+c).
$$
The three coordinates diagonalize the action of the two commuting
source permutations $(8\ 9)(10\ 11)$ and $(8\ 10)(9\ 11)$.
Count only the formal coefficients of $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.
For every nonzero source over a field of characteristic zero,
the first-current rank is
$$
 \min\{5,1+[a\ne0]+2[b\ne0]+2[c\ne0]\}.
$$
Brackets give one for a true condition and zero otherwise.

## Exact transfer

Use the three original injections at $8,9,10$ against 11 on each of
the sixteen labels, numbered from zero in edge-major order. In the
[incidence and symmetry equations](../five-loop-completion/current_relations.py)
there are 153 rows of rank 43. The five free slots are
$40,41,45,46,47$. The signed 24-row minor of the original density
has 707,254 monomials. The driver tests both recorded evaluations
at degree 24 before integrating four two-edge chains.
It recovers the [bare record](path_bare.md) with 133,016 series
terms and 247,651 scalar terms at level eight.

For each slot use the [chain transfer](z5_first.md) and level nine.
Order the series variables with the three arms at vertex 3 last.
In lexicographic order all terms with the same exterior powers are
consecutive and the total arm degree is fixed. In logarithmic
measure, arm powers $i,j,k$ give triangle powers $i+j,i+k,j+k$
and a perimeter power $9-i-j-k$. For each common exterior tuple
perform the entire signed sum before dividing by any perimeter
power. The three pair sums determine the original powers uniquely.
No triangle edge coincides with an exterior edge. This permits
streaming without a second collection step.

The [reciprocal map](path_bare.md#terminal-evaluations) sends each
triangle or exterior power $u$ to the Schwinger power $9-u$ at the
recorded target slot. The position power is then $u$. The transformation sends
9,994,275 series terms to 16,807,370 scalar
terms in all. The files store the integer coefficients with
denominator $840^4$, tested by exact division in each case.
For the strict face inequalities assign a base-256 digit to each
of the 48 induced edge sets on $r+1$ vertices having more than
$r$ edges. Start each digit at $128+9r-1$ and subtract the sum of
its position powers. Here $2\le r\le5$ and the total sum of all
powers is 54, so neither borrow nor carry crosses any digit.
All top bits must remain set. The individual powers lie between
one and eight, which also proves strictness on the other proper
vertex subsets of size at least two.

In the [paired layout](../zigzag-angular/paired.py), order the
positions as $(5,4,6,0,1)$ and $(8,7,9,2,3)$, then $10,11$.
The final position joins anchors at unit distance. Its power
remains in the gamma weight and all face inequalities.
For each power of position 10, group the two ordered spectral
shapes with the same gamma factors as in the bare calculation.
Use [signed square coordinates](matrix_product.md) separately
on both sides before summing the path products. A zero placeholder
at the largest distance power preserves the original common
denominator. The result has 105,098 plane terms in total.
All diagonal contributions vanish. Rational Euler bounds certify
31 positive and 15 negative readings, with two zeros at 17 and 25.

## Normal form

Let $K$ be the bare row. Let $A$ be the reading on edge 15 for
$a=1,b=c=0$. For the pure $b$ direction let $B_1$ be minus half
the reading on edge 13, and $B_2$ the reading on edge 15.
Define $C_1,C_2$ using the pure $c$ direction in the same order.
The exact rank test gives a basis $K,B_1,B_2,C_1,C_2$ and the relation
$$
 A=p_0 K+p_1B_1+p_2B_2+p_3C_1+p_4C_2
$$
with $(p_0,p_1,p_2,p_3,p_4)=(15/8,0,-1,0,1)$.
In particular, at the charge $(1,1,1,-3)$ the reading on
$7\to11$ is exactly $15K/8$. Conservation gives $9K/8$ on
$5\to11$. The two graph symmetries transport this splitting
to all four source sites, orienting the two edges towards the
site with charge $-3$. Every response can be written
$$
 (u_0a+u_1b+u_2c)K+u_3aA+b(u_4 B_1+u_5 B_2)+c(u_6 C_1+u_7 C_2).
$$
The matrix of sixteen rows $u$ has rank eight. Consequently all
eight coefficients can be specified by rational linear combinations
of the original labels. The rank formula follows by taking only
the active groups. Every proper subset of the three groups is
independent modulo $K$.

## Sharp bounds for fixed mixtures

Remove the bare term by replacing $A$ by $A-p_0K$. Change bases
within each of the two pairs so that $A=B_1+C_1$ in the new notation.
Five mixtures with no external bare row are
$$
 cK+bB_1,\qquad b B_2+aA,\qquad aK+c C_1,\qquad
 c C_2+aA,\qquad bK.
$$
If $bc\ne0$, the last gives $K$, the first and third recover $B_1,C_1$
and the other two recover $B_2,C_2$. If $b=0,c\ne0$, the first gives
$K$ and the second gives $aA$. If $b\ne0,c=0$, the last gives $K$
and the fourth gives $aA$. For pure $a$ the second and third give
both required rows. Thus five suffice and are necessary by the full
rank. With $K$ supplied omit the fifth mixture, giving the sharp
bound four.

For incidence padding, meaning the ability to produce a constant
unit by conservation for any nonzero charge, adjoin three incidence
combinations giving $a,b,c$ to the first four mixtures. Three
independent such functionals are necessary to avoid a common
nonzero kernel. They give only the bare row upon integration, so
at least four other mixtures are needed. Hence seven are sharp.

## Every subset of labels

Restrict the matrix of rows $u$ to the selected labels. For any
nonempty proper subset of active groups, the corresponding columns
among $3,4,5,6,7$ must be independent, and with $K$ supplied this
suffices on that stratum. Without $K$, the active charge columns
among $0,1,2$ must have no all-nonzero combination in their span
modulo the selected response columns that gives zero. Equivalently,
at least one of those charge columns must be independent of all
the others together with the active response columns. Indeed a
vector space over an infinite field contained in a finite union of
coordinate hyperplanes is contained in one of them.

For $abc\ne0$, first consider the five response columns with $K$
supplied. Rank five before taking account of the relation suffices,
and rank below four fails. At rank four let $z$ be a nonzero vector
in their right kernel, indexed from zero. Then $z_0\ne0$ by the test
on $a=0$. The rank drops exactly when
$$
 z_0/a-(p_1z_1+p_2z_2)/b-(p_3z_3+p_4z_4)/c=0.
$$
Indeed the five rows $aA,bB_1,bB_2,cC_1,cC_2$ modulo $K$ have one
relation, and the selected combinations lose rank precisely when
their coefficient space contains that relation. The displayed
equation has no all-nonzero solution exactly when both numerators
after the first are zero. Finally every actual subset passing all
these tests and the proper-stratum tests without $K$ has at least
one of the first three columns independent of all seven others,
as checked directly. It therefore supplies $K$ also on $abc\ne0$.

For padding the complement must separate the four sources, by the
[incidence argument](directions181.md#ordered-insertions). The receipt
counts the three tests at each cardinality in order of supplied bare
row, labels alone, and padding. The sharp counts are

| Data available | Minimum | Sets of that size | First set |
|---|---:|---:|---|
| Bare row supplied | 5 | 1,344 | $0,1,3,8,11$ |
| Readings alone | 7 | 352 | $0,1,5,6,8,11,15$ |
| Incidence padding | 8 | 1,792 | $0,1,3,5,6,8,11,13$ |

For any ordered word of nonzero directions a padded selection
includes the first span of each direction by using unit combinations
at all other positions. Thus the full five-channel lower bound
holds whenever some position has $b\ne0$ and some, possibly the same,
has $c\ne0$.

~~~sh
archive=$(mktemp -d)
for job in scalar 40 41 45 46 47
do
    python3 -B paired_first.py --archive "$archive" --worker "$job" || exit 1
done
python3 -B paired_first.py --archive "$archive" | cmp - current_173.json
python3 -B directions173.py | cmp - directions173.json
~~~
