# Four independent charges and the 33 exceptional low directions

[Original graph 169](current_169.json) · [Three preceding graphs](direct_three.md) ·
[Proof computation](direct_four.py) · [Exact records](direct_four.json)

On each of graphs $81,87,112,169$ prescribe a separate nonzero
balanced charge $(a,b,c,-a-b-c)$ on $8,9,10,11$. Use the same set
of original edge labels on all four graphs. The question is when the
selected first-current rows span all first-current rows of the four
graphs together, allowing specified bare rows as additional data.
Work with formal coefficients in the order
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$.

**With no bare row supplied the minimum is three labels over the
rationals and four over the reals and algebraic closure.** Out of
$\binom{16}3=560$ triples, 156 work for every rational choice.
Their exceptional low directions, defined below, form finite
sets with the following sizes and irreducible degrees over the
rationals. The real column counts directions with multiplicity
across label triples.

| Triples | Size per triple | Degrees per triple | Real count |
|---:|---:|---|---:|
| 117 | 33 | 33 | 1,371 |
| 37 | 33 | 7 and 26 | 533 |
| 2 | 21 | 7 and 14 | 30 |
| 156 | | | 1,934 |

In particular all 156 triples work over every number field of
degree divisible by none of $7,26,33$. More precisely a triple
fails over a characteristic-zero field exactly when the field
contains a root of one of its listed factors. For $(0,1,15)$
the degree is 33 and exactly three roots are real.

## Graph 169 and the low coordinates

Use the [first transfer](z5_first.md) with one star at 5 and the
[distance basis](paired_basis.md) on the resulting two-path graph.
The original signed numerator has 117,518 terms. Number slots from
zero by $3j+k$ for label $j$ and unit source $8+k$ against 11.
Edge 15 is $9\to10$. The difference of slots 46 and 47 is the
direct transfer, whose mean is $3/8$ times the bare row by the
[dipole law](chain_omissions.md). Of the 48 slots the conservation
relations fix 33 from the others, and this difference fixes one
more. Integrate $27$–$29$, $33$–$38$ and $42$–$46$ at denominator
power nine. There are 6,600,821 scalar terms, 162,443 plane rows,
no surviving diagonal part, 14 positive and 34 negative entries.

Call the first three coordinates low and the last two high. On 169
the high pair vanishes except at labels $0,1,4,6,15$, where it is
$$
 (a+b+c)\frac{71}{2594592000}(1,0)
$$
times $+1,-1,+1,-1,+1$ respectively. The bare row $K_{169}$
is low. Conservation recovers it from all rows for any nonzero
charge. On $2,3,7,11$ the six two-row determinants of the low
rows after clearing their first coordinate against $K_{169}$
span all ternary quadratics. Thus those rows together with
$K_{169}$ always span the low space. The
[preceding three graphs](direct_three.md) have the same low
span and their high pairs are $a$ times a label-dependent scalar
times $(r_i,1)$ with three distinct slopes $r_i$. Thus all four
high lines are distinct. The full dimension is three plus the
smaller of two and the number of graphs with active high charge.

Any triple omitting the entire high support of some graph fails by
activating only that graph. This rules out 355 triples even with
all bare rows. Otherwise a functional killing the selected rows
but not the full span must have nonzero low part $h$. Conversely
every such functional with nonzero low part proves failure, since
the full span contains the low space. With at most two labels and
at most two supplied bare rows, take any nonzero low functional
annihilating those bare rows. In each graph the chosen readings
give at most two linear equations on three charge coordinates.
This proves the lower bound of three. Four labels $0,1,3,10$
always suffice. The first three give the low space from the
preceding three graphs, as proved there. Label 10 sees all three
of their high lines when active, and label 0 sees that of 169.

## Elimination with independent charges

Write $(u,v)$ for the high part of the functional. On 169 use
charge coordinates $(a+b+c,b,c)$, so its last two low columns
subtract the first one. On each preceding graph keep $(a,b,c)$.
For each graph $i$, pairing the three low columns at the three
chosen labels with $h$ gives columns $A_i,B_i,C_i$. The high
pair is the first charge coordinate times a label column $c_i$
times the direction $(r_i,s_i)$ just described. Put
$$
 F_i=\det[A_i,B_i,C_i],\qquad D_i=\det[c_i,B_i,C_i].
$$
A nonzero charge exists in the kernel on this graph exactly when
$$
 F_i+(r_i u+s_i v)D_i=0 .
$$
These are four equations on two unknowns. The low direction is
the projective class $[h]$ for which they are consistent. Scale
$u,v$ together with $h$. Any supplied bare row imposes the further
condition $h\cdot K_i=0$.

Of the 205 triples meeting all supports, 49 have a rational solution.
The receipt gives witness indices in the ordered list $(1,2,3)$,
the four $K_i\times(2,3,5)$ and the six $K_i\times K_j$ for $i<j$,
using only their low entries. Consistency is equality of ranks of
the last two columns and the full matrix with rows
$$
              [F_i,\ r_iD_i,\ s_iD_i].
$$

In 154 of the remaining triples no three $D_i$ vanish together
at a projective point. Hence the last two columns always have
rank two, and the four maximal minors, each of degree seven,
give exactly the consistency equations. The test for three forms
of degrees $e_1,e_2,e_3$ checks that all their monomial multiples
at degree $1+\sum(e_j-1)$ span that whole degree modulo
$1000000007$. The same rank holds in characteristic zero by
lifting a nonzero minor.

The other two triples are $(4,5,10)$ and $(4,5,11)$.
Here $D_{112}=0$ identically. Require $F_{112}=0$ and the
determinant of the three other rows to vanish. On that cubic no
two remaining $D_i$ vanish together, by the same test. The
resultant of the cubic and septic has degree 21 and is squarefree.

## Why the degree is 33

Write the low direction as $[x:y:z]$. Order the four minors by
lexicographic triples of graph indices, and take their linear
combinations with coefficients $(1,w,w^2,w^3)$ at $w=1,2,3,4$.
This invertible change gives four forms $L_1,\ldots,L_4$.
Set $y=1$ and eliminate $z$ between $L_1$ and each remaining
form. Clear constant denominators and use integer interpolation
at $x=0,\ldots,49$. Each form has a nonzero constant leading
coefficient in $z$. The first resultant has degree 49 and is
squarefree. Thus $L_1,L_2$ are coprime and have no common point
at $y=0$, since the leading resultant coefficient tests precisely
the binary restrictions there. Every common point has a distinct
$x$ and its $z$ lies in the same field. Indeed a common divisor
of degree at least two after specialization would give Sylvester
corank at least two, forcing a multiple zero of the determinant.
The same argument applies in degree 21 above.

For completeness the length calculation can be done directly.
Use the four minors with their alternating signs as generators.
Every polynomial relation among them comes from the three columns
of the displayed matrix. Over the fraction field this follows
from rank three. Cramer's rule on each three-row submatrix shows
that the reduced denominators of the three multipliers divide
every nonzero maximal minor, so are units by coprimality.
The columns are independent. Their degrees are $3,2,2$, hence
the Hilbert series of the homogeneous quotient is
$$
       \frac{1-4t^7+2t^9+t^{10}}{(1-t)^3}.
$$
The eventual dimension is $(-4\cdot7\cdot6+2\cdot9\cdot8+
10\cdot9)/2=33$. This is also the affine dimension after $y=1$.
Indeed the restrictions of $L_1,L_2$ at $y=0$ generate every
binary form from degree 13 on by coprimality and a dimension
count. Multiplication by $y$ is therefore eventually surjective
and then bijective. The affine quotient is reduced because it is
a quotient of the algebra for $L_1,L_2$, already a product of
fields by the squarefree resultant and the linear common divisor.

All 33 projected points occur among the roots of the gcd of the
three resultants. That gcd has degree 33 in every test, so there
are no extraneous roots. The linear equations then supply $u,v$
and a kernel vector on each graph over the root field itself.

## Arithmetic and bare rows

Each factor has a squarefree reduction of full degree $n$ with
a single cycle, one with degrees $1,n-1$, and one in which the
only even degree is two. The Frobenius permutations give
transitivity, then double transitivity, and a transposition by
an odd power. Thus the group is $S_n$. For example the factor
on $(0,1,15)$ has these patterns at $269,37,349$, the last
degrees being $1,1,2,29$. For real counts split the positive
half-line at one, using $1+2t$ and $1/(1+2t)$ with $t>0$.
Clear positive denominators, repeat until each sign-variation
count is zero or one and apply Descartes' rule. Repeat with
the argument negated. Irreducibility excludes rational boundary
roots. Each triple has an odd-degree factor, proving the real
lower bound.

After identifying repeated polynomials the splitting group is
$$
 S_{33}^{103}\times S_{26}^{33}\times S_{14}^{2}\times S_7^{35}.
$$
It is linearly disjoint from the prior compositum of 499 septic
splitting fields. The receipt checks ranks 173 and 672 over
$\mathbf F_2$ of the quadratic-character matrices of discriminants,
excluding primes dividing any discriminant. This proves square
class independence. For these symmetric groups every nontrivial
quotient has a sign quotient. If a further splitting field met
the previous compositum nontrivially, its quadratic sign field
would be a product of earlier sign fields, contradicting that
rank.

The numbers of successful triples with some bare rows supplied are

| Supplied graphs | Rational | Real | Algebraic closure |
|---|---:|---:|---:|
| 81 or 87 alone | 173 | 168 | 168 |
| 112 | 171 | 163 | 163 |
| 169 | 192 | 171 | 171 |
| 81 and 87 | 185 | 185 | 185 |
| 81 and 112, or 87 and 112 | 189 | 189 | 189 |
| 81 and 169, or 87 and 169 | 200 | 200 | 200 |
| 112 and 169 | 194 | 194 | 194 |

For one supplied bare row restrict $h$ to its annihilating line.
Test the point at infinity and factor the affine common divisor
of the maximal minors, including $F_i$ whenever $D_i$ vanishes
identically there. For each candidate root impose $D_i=0
\Rightarrow F_i=0$. This last test is necessary and sufficient
alongside the minors, even at rank zero or one of the last two
columns, since high lines are pairwise distinct. An identically
zero common divisor is handled by an explicit rational witness.
Two bare rows determine a single rational low direction by their
cross product. In all these cases $0,1,10$ work over the
algebraic closure. Any three bare rows span the low space, and
then precisely label 15 alone suffices, since it meets all four
high supports.

## Replay

Run in this directory. The first command creates the first tensor
from the original graph. The last command needs only tracked inputs.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 169 --archive "$archive/htf169" | cmp - current_169.json
python3 -B direct_four.py | cmp - direct_four.json
~~~
