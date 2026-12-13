# All ten columns of the level-36 lift at eighteen flavours

For physical rank two and eighteen auxiliary flavours, let \(Q\) be the
classical differential and \(\Delta\) the one-sided endpoint operator of
the [original construction](../README.md). The coefficient archive here
gives a representative with the original 633-term affine seed as its
zero column, with the determinant vacuum \((\det m)^2\) understood.
The checked equations are

\[
 \Delta C_0=0,\qquad
 \Delta C_{j+1}=-Q C_j\quad(0\le j<9),\qquad Q C_9=0 .
\]

The Berezin integral kills each positive-antifield column. The original
vacuum integral is
\[
 18!\,19!=778817392288148379660189696000000 .
\]
Divide the displayed sum of columns by this integer to obtain the
normalized preimage of \(O_1\).

## What is stored

The archive is an exact, factored expansion in the original decorated
trace algebra. Each summand has a physical-letter sequence, ordered row
marks, a permutation of target columns and a rational coefficient.
The [reader](coherent_archive.py) can return any such summand without a
linear solve or a search. Two indices specify a summand in a dense part
of the expansion, the stored word record and a right permutation of its
active rows. Simultaneously conjugate permutations with identical marks
share a coefficient. The correction in the first column has its own
records. All ten columns are included.

The representation retains repeated terms across different choices of
these indices. The total **3,524,041,247,232,241,753,941** counts summands
before collecting equal final diagrams. No assertion is made about how
many distinct nonzero monomials remain after full collection in the
original meson coordinates. Individual inverse entries are formal
localized expressions. The regular polynomial groups are identified
below, before Berezin integration.

The intermediate construction with all nine original links marked
\(y\) has the following sizes. The final zero column instead has the
original 633 pure-\(x\) terms, and the final first column additionally
has 118,044 stored correction records.

| Column | Substitutions before symmetry | Stored signed words | Permutation weights by cycle type | Physical splits |
|---:|---:|---:|---:|---:|
| 0 | 633 | 633 | 30 | 13,116 |
| 1 | 13,116 | 11,340 | 97 | 235,884 |
| 2 | 117,942 | 93,768 | 340 | 1,816,956 |
| 3 | 605,652 | 459,032 | 977 | 7,845,984 |
| 4 | 1,961,496 | 1,446,666 | 2,627 | 20,809,680 |
| 5 | 4,161,936 | 3,022,584 | 6,437 | 34,759,872 |
| 6 | 5,793,312 | 4,175,572 | 14,953 | 35,746,368 |
| 7 | 5,106,624 | 3,681,336 | 32,680 | 20,708,352 |
| 8 | 2,588,544 | 1,888,080 | 68,356 | 5,177,088 |
| 9 | 575,232 | 432,608 | 136,936 | 0 |

The signed word and permutation tables contain respectively 15,211,619
and 263,433 records. The [independent full word replay](verified-coherent.json)
includes the exact number of uncollected summands in each intermediate
column. The [pure-seed replay](pure-seed.json) gives the final inventory.

## A substitution that solves the whole descent

Use the original comparison algebra of [the one-sided proof](uniform-lift.md).
Write \(x\) for an ordinary link, \(y\) for an inverse link and \(h\) for
an odd antifield link. Before conversion to the original permutation
weights, the endpoint operation is the odd derivation with
\(d h=x+y\). Its two terms are denoted \(d_x,d_y\).
The physical differential inserts an ordinary link. In this section
subscripts on a physical differential specify the link to insert.

Use the original field indices 0, 1, 2 for the even single-coordinate
letters, 5, 6, 7 for the odd two-coordinate letters and 14 for the even
three-coordinate letter. For each field \(a\), let
\((s,b,c)\) range over the ordered splittings in `ALG.Q[a]`, with sign
\(s\), so that \(Q_x a=\sum s\,b x c\). Let \(|b|\) be physical parity.
Define the following finite substitution on each field,

\[
 B(a)=a-\sum_{(s,b,c)}s(-1)^{|b|} b h c
      +\sum_{(s,b,c)}\sum_{(t,u,v)\text{ splitting }c}
         s t\,b h u h v .
\]

It contains 1, 3 and 13 terms according to the number of odd coordinates
of the field. Each term has its original field's total parity. The two
local equations are

\[
 (Q_x+d_x)B(a)=0,\qquad
 d_y B(a)=-\sum_{(s,b,c)}s B(b)yB(c).
\]

For example \(B(5)=5-0h1+1h0\), where digits are field labels.
The [replay](verify_coherent.py) checks both equations as signed
multisets of open words on **all seven** fields. In the second equation
the field 14 has eighteen occurrences on each side. For a product of
fields the exterior sign from its earlier factors is the same on the two
sides, since every substituted factor retains its total parity.

Now take each of the 633 products of traces in
[`centered_level_36()`](../primary.py), replace each field by its
substitution and every original link by \(-y\). There are nine original
links, including the closing link of every trace. The intermediate
column \(j\) consists of terms with exactly \(j\) occurrences of \(h\).
No choices of trace subtractions have been omitted. The first local
equation pairs every physical split of column \(j\) with an ordinary-link
endpoint of column \(j+1\). The full record check gives exactly the
physical split counts above and separately recovers those counts as
\((j+1)\) times the next column's number of raw substitutions.
The terminal column consists entirely of single-coordinate letters and
has zero physical differential.

### The inverse-link equation

The second local equation reduces the remaining variation to the
boundary differential of \(O_1\) on the substituted matrices, with
the ten resulting ordinary links replaced by inverse links. The
[original matrix calculation](../matrix_check.py) reevaluated in the
replay gives 7,222 formal residual traces and zero polynomial on
independent rank-two matrices.

To see precisely what this implies, polarize physical occurrences by
distinct slots. For each slot \(i\) use an independent marker \(\xi_i\)
of the prescribed physical parity and its diagonal matrix unit. Factor
the inverse-link matrix in the **comparison algebra** as
\(y_{ij}=\ell_i r_j\), with \(\ell_i\) a two-component row and \(r_j\)
a two-component column. Keep the \(h_{ij}\) as independent odd variables.
The matrices between successive inverse links are ordinary two by two
superalgebra-valued matrices. A single slot contributes
\(r_i\xi_i\ell_i\), a two-slot path contributes
\(r_i\xi_i h_{ij}\xi_j\ell_j\), and a three-slot path contributes
\(r_i\xi_i h_{ij}\xi_j h_{jl}\xi_l\ell_l\). Sum the appropriate
signed paths for each field. Their total parities are those of the
boundary matrices. The polynomial identity therefore holds on them.
Taking the multilinear coefficient in the markers and retaining every
odd-link monomial proves zero on the generic rank-two inverse-link
matrix, including the simultaneous exterior signs for repeated letters.

At fixed remaining labels this kernel is exactly the kernel of the
positive permutation Gram matrix on the ten inverse rows. This follows
by pairing the permutation tensors on two-dimensional factors, as in
the [labelled proof](uniform-lift.md). Thus it is killed by the actual
coefficient conversion below. This argument uses rank two on the
comparison variables. It imposes no extra rank relation on the original
formal mesons.

## Exact conversion to the original differential

Let \(A\) be the active rows marked \(y,h\), and \(Y\) those marked
\(y\). For a set \(S\) write \(c_S(\pi)\) for the number of cycles of a
permutation of \(S\), including fixed points. The right permutation
coefficient on the original wiring is the corresponding entry of

\[
 F_{Y,A}=
 \left(\sum_{\pi\in S_Y}2^{c_Y(\pi)}\pi\right)
 \left(\sum_{\rho\in S_A}\operatorname{sgn}(\rho)
           18^{c_A(\rho)}\rho\right)^{-1}.
\]

Other rows are fixed. The negative central element is invertible on
every required set because \(|A|\le18\). Each coefficient of the
positive one counts two-colour assignments constant on the cycles.
For each assignment symmetrization within each colour produces an
alternating minor of inverse empty-meson entries, since their target
endpoints are odd. Each such minor equals a signed complementary minor
divided by \(\det m\). The two colour groups therefore require only
\((\det m)^2\). The negative inverse commutes with the positive sum,
so this grouping applies to the full coefficient table.

For a distinguished antifield row \(i\) and a set \(S\) excluding it,
put \(J_i(S)=\sum_{j\in S}(ij)\). The two exact identities used in
the original endpoint replay are

\[
 F_{Y,A}\bigl(18-J_i(A\setminus\{i\})\bigr)
     =F_{Y,A\setminus\{i\}},\qquad
 F_{Y,A}\bigl(2+J_i(Y)\bigr)=F_{Y\cup\{i\},A}.
\]

The first right-hand side fixes the removed row. They are the two
terms of the original differential, with the common sign of the
earlier antifields. The physical differential preserves the active
labels up to order-preserving relabelling and adds an ordinary edge.
Consequently the two local cancellations above apply to the actual
weighted diagrams. A physical split is paired with the full sum of the
corresponding endpoint contributions, including all transpositions.

### Exhausting the coefficient table

The [integer calculation](coloured_inverse.cpp) uses simultaneous
conjugation of the wiring and the marks. One class is a multiset of
cyclic binary words on the alphabet \(y,h\). When an endpoint is
distinguished its cycle is kept first with this row at the start.
Multiplication by a transposition of the distinguished row with one
other row splits its cycle or joins two cycles. The code lists every
such neighbour, with multiplicity. The [log](coloured-inverse.log)
records ordinary and distinguished classes separately. At eighteen
slots it checks 999,149 distinguished classes.

To insert a row, start with the preceding table extended by a fixed
point. For a new inverse row first apply \(2+J_i\) on the existing
inverse rows. For an antifield no such factor is needed. To divide by
\(18-J_i\) on \(n\) active rows use the polynomial
\(p(t)=\prod_{a=1-n}^{n-1}(t-a)\). The divided difference
\((p(18)-p(t))/(18-t)\), evaluated at the star operator and divided
by \(p(18)\), gives the candidate inverse. The star has the integer
spectrum proved in the [stable calculation](../README.md).
The program additionally remultiplies every candidate by the original
operator, compares all choices of distinguished row, and independently
reconstructs the ten-inverse table to check the second identity.
All entries use integers and a common positive denominator per table.

## Restoration of the original zero column

Use the original order of the nine slots of each source word. On that
wiring take the sum

\[
 B_{\mathrm{seed}}
   =\sum_{i=1}^{9}(-y)_{1}\cdots(-y)_{i-1}
      h_i x_{i+1}\cdots x_9 .
\]

These are row marks, with antifields ordered before the physical
exterior markers. Multiply by the original affine coefficient and
convert each term using its own active set. The endpoint is the
telescoping difference between the pure-\(x\) and all-\((-y)\) seeds.
Adding \((\Delta+Q)B_{\mathrm{seed}}\) to the intermediate solution
therefore restores the exact original seed. Only the first column
additionally changes, by \(QB_{\mathrm{seed}}\).

The [correction calculation](pure_seed.py) expands all 5,697
homotopy terms, all 118,044 first-column corrections, and checks the
original endpoint recurrence on all 187 distinguished prefix classes.
The corrected endpoint reproduces the negative of all 7,222 original
residual coefficients. The full classical differential of the correction
vanishes. [Correction receipt](pure-seed.json) ·
[Independent coefficient and direct Berezin review](../../../../../notes/reviews/2026-12-13-colour-gram.md)

## Reading and reproducing the archive

The [word index](coherent-index.gz) gives the ordered list of trace
groups for each source term. A group contains consecutive copies of
one original trace. Rotations stabilizing the source trace and
permutations of identical traces act with positive sign, since a
negative stabilizer would already annihilate the source. Substitute
within these groups and retain exact multiplicities. Distinct local
substitution words have a unique originating letter. Inside a group,
move all odd connections before the physical fields with the full
exterior sign. The factors run in Cartesian order, last factor fastest.
The [binary record stream](coherent-coefficients.gz) stores an unsigned
one-byte column number and a signed, little-endian two-byte coefficient
multiplied by three, including the signs for crossing earlier groups.
The [independent replay](verify_coherent.py) reconstructs each trace
group from the original cyclic convention and checks every binary record.

In the [permutation table](coloured-inverse.txt.gz) a header gives
the inverse count, antifield count, denominator and number of records.
Each following line gives a class key and numerator. Rotate each cycle
to its smallest binary word with \(y=0,h=1\). Sort cycles by length
and then by binary word. Read a base-four digit per slot, twice the
binary digit plus one for the last slot of each cycle. The length is
known from the header. The [correction stream](pure-seed-correction.gz)
uses explicit physical slots, wiring, marks and three times the signed
coefficient, with its own [prefix table](prefix-inverse.txt). The
reader multiplies these weights and applies the right permutation
before any further collection. No part of the coefficient is estimated.

From this directory, read individual terms or replay the checks.

```sh
python coherent_archive.py --part seed --record 0
python coherent_archive.py --part main --record 0
python coherent_archive.py --part correction --record 0
python coherent_words.py
python verify_coherent.py
python pure_seed.py
```

The default main index retains the intermediate all-inverse zero column
for checking the homotopy. Use `Archive().column(j)` for the corrected
sum. This is a streaming interface. For large columns use random access
by record and right permutation. The [word writer](coherent_words.py)
uses NumPy. The independent coefficient replay uses Python integers.
To reproduce the permutation tables with the GNU multiprecision library,
use a temporary directory for the uncompressed output.

```sh
work=$(mktemp -d)
g++ -std=c++17 -O3 coloured_inverse.cpp -lgmpxx -lgmp -o "$work/inverse"
"$work/inverse" "$work/weights.txt" > "$work/log"
cmp "$work/log" coloured-inverse.log
gzip -cd coloured-inverse.txt.gz | cmp - "$work/weights.txt"
"$work/inverse" --prefix "$work/prefix.txt" > "$work/prefix-log"
cmp "$work/prefix.txt" prefix-inverse.txt
cmp "$work/prefix-log" prefix-inverse.log
```
