# Nonincident triangles and four common rational readings

In the historical bulk-three family, suppress the four marked
bivalent vertices $8,9,10,11$. On the 136 graphs with core
`V8_1` consider the following intrinsic condition. One triangle
has a single marked subdivision. The other has one side carrying
two marked subdivisions and another side carrying one. The
two triangles are disjoint and joined by an edge. This selects
exactly **nine** cases. Six are the
[incident placements](z5_triangles.md). On
[178](current_178.json), [179](current_179.json) and
[180](current_180.json) the singly marked side of the first
triangle is opposite the joining vertex.

On all nine graphs a **single integer matrix of four linear
measurements** of the original edges retains the full first
coefficient span for every nonzero rational charge. This works
without supplying the bare value. The [matrix and certificates](v7_triangles.json)
use the same eight indices in order
$0,1,3,5,7,10,13,15$. The individual minima with no bare value
supplied are as follows.

| Field | Minimum |
|---|---:|
| Rational numbers | 4 |
| Real numbers, negative determinant in the receipt | 4 |
| Real numbers, positive determinant in the receipt | 5 |
| Complex numbers | 5 |

In particular the real and complex minima here concern fixed
linear combinations over the indicated field, tested against
all directions over that same field. The four rational mixtures
are fixed across graphs. The four or five mixtures giving the other
upper bounds may depend on the graph.

## First tensors and charge planes

For the three new graphs use [the original transfer](z5_first.md),
replacing the second star by the [paired reduction](path_bare.md).
There is one trivalent elimination on the suppressed graph. It
ends at `V7_2`. The signed scalar numerator and its first
insertions are at denominator powers eight and nine. Apply
the paired angular expansion at power nine and the same real
Euler reductions. For edge 15 oriented between the two adjacent
sources, the direct dipole average gives
$F_{46}-F_{47}=3K/8$ at 178 and 180, $F_{47}=3K/8$ at 179.
Here the numbering is three times the edge index plus the
zero-based source direction, and $K$ is the bare period.
This leaves fourteen computations per graph. The receipts
retain the original signed coefficient vectors. In particular
there is no $\zeta(7)$ component in these three cases.

Use balanced charges $(a,b,c,-a-b-c)$ as before. In addition
to the bare vector retain the $\zeta(3),\zeta(5)$ coefficients
and one further coordinate, the $\zeta(3)^2$ coefficient. The
$\zeta(7)$ coefficient is a fixed multiple of this last coordinate
on each graph, including multiple zero. These are formal
coefficients throughout. The [calculation](v7_triangles.py)
uses only the first tensors once computed.

For each graph the last coordinate in every row is a constant
multiple of one linear form. This form is the charge of the
solitary subdivision, up to sign. Take the rows without this
coordinate, remove the bare line and clear denominators separately
on each row. Four independent rows remain. The same linear
equations as in the [binary proof](z5_mixed.md) put the two
low columns of these four rows into the form
$$
 X=(A,B,C,0)^{\mathsf T},\qquad Y=(0,A,B,C)^{\mathsf T}.
$$
Here $(A,B,C)$ is an invertible linear transformation of
$(a,b,c)$. Equivalently the two columns represent multiplication
of the binary quadratic $q=A u^2+Buv+C v^2$ by $u,v$. In
particular these columns are always independent for a nonzero
charge. The last coordinate uses a linear form
$f=f_0A+f_1B+f_2C$ in these coordinates. The tested determinant
is $f_0 f_2-f_1^2$ after primitive rescaling of $f$.
All nine determinants are nonzero.

The bare column can be prescribed freely as a linear form in
each reading by conservation at the three source vertices.
Thus the five-dimensional space of rows modulo bare, consisting
of the four multiplication rows and one high row, gives eight
dimensions before taking the quotient. This rank is also checked
directly. In particular the first span has rank four when
$f\ne0$ and three on the nonzero part of $f=0$. This proves
the lower bound four for a fixed list of readings. These ranks
remain lower bounds with arbitrary nonzero charges prescribed in
additional slots, by inserting a pointwise one there.

## One matrix over the rationals

Exactly 95 eight-sets have complement a forest with precisely
one marked source per component on every one of these nine graphs.
Their readings determine all pointwise currents by solving for
the remaining tree flows. Use the lexicographically first set.
For each graph choose one prime $p$ and $g$ so $t^3-g$ is
irreducible modulo $p$. Normalize $q$ integrally so its map of
charge coordinates is invertible modulo $p$.

Construct three mixtures on these eight indices with the following
columns, in order bare, two low, high, identifying ordinary
polynomials of degree at most two with column vectors of length
three in ascending powers. Use $q=A+Bt+Ct^2$ in this notation.
$$
            t^2 q,\qquad q,\qquad tq,\qquad 0
            \pmod{t^3-g}.
$$
These are possible over the rationals by the four multiplication
rows and freedom in the bare column. Take the fourth mixture to
be any row carrying the last coordinate. The script solves these
equations exactly and chooses distinct primes avoiding the
denominators of the resulting mixture matrices. Combine the
four-by-eight matrices entrywise by the Chinese remainder theorem.

To see why the result works, fix one of the graphs. Use its
**local** four mixtures as part of a basis of the eight-dimensional
row space. On going to the common matrix we must retain control
also of the high-column elimination. The script checks that the
entire change to the following eight coordinates is invertible
modulo this graph's prime. These coordinates are the three
bare coefficients, the four cubic measurements and the
coefficient on the chosen fourth mixture. Consequently in these
coordinates the common rows differ from the prescribed rows
by multiples of $p$ with $p$-integral coefficients. Eliminate the
fourth coordinate of the first three rows using the fourth row.
The pivot is one modulo $p$. These three rows have identically
zero high entries and, after reduction, exactly the three
columns displayed above. Scale the charge to a primitive integer
triple. Its reduction gives nonzero $q$ in the cubic field.
Multiplication by $q$ is invertible there, hence the three lower
columns are independent over the rationals. The fourth row adds
the high column precisely off its vanishing plane, as required.

There is a useful field extension of the argument. For a number
field of degree prime to three, choose a prime over $p$ of residue
degree prime to three. Such a prime exists by summing ramification
indices times residue degrees. The cubic remains irreducible
over its residue field. Scaling the charge locally as before
proves exactly the same assertion.

## A sharp extension of the four rows

Append the four rows recorded in the extensions section of the
receipt in the indicated order. Five rows now suffice over the
algebraic closure **with** the bare coefficient given. They span
the full five-dimensional row space modulo bare before choosing
a charge. Six suffice over the algebraic closure **without** it.
Eliminate the fourth high entry from the other five. Their ten
three-row determinants on the three remaining columns span all
ten ternary cubics. Indeed their values at $(1,i,j)$ for
$i,j\ge0$, $i+j\le3$ have nonzero determinant at the auxiliary
prime in the receipt. They cannot vanish simultaneously at a
nonzero charge. Finally the eight-by-eight matrix is invertible,
giving every pointwise current and thus every product by
multilinearity.

The six-row statement is sharp even separately on each graph
**among rational extensions of the four fixed rows**. This is
stronger than exhibiting a bad direction for the particular fifth
row in the receipt. It applies to every rational linear combination
of all sixteen original readings offered as a fifth row.

To prove it, fix a graph and its designated cubic prime. After
eliminating the high entries by row four, the question off $f=0$
is rank three of a four-by-three matrix of linear forms. The
first three rows reduce to the cubic multiplication matrix above.
We may assume the additional low row is independent over the
rationals, since failure after adjoining any independent row implies
failure without it. Among the nine coefficients of a row choose
three pivot coordinates on the original three rows which remain
independent modulo $p$. Subtract combinations to clear these
coordinates of the new row and rescale so the remaining coefficients
are integral at $p$, with some unit. Its reduction is independent.

There is a projective charge with rank at most two over the
algebraic closure. Indeed the locus of four-by-three matrices of
rank at most two has codimension two, by solving on an invertible
two-by-two block. Apply the projective dimension theorem to the
image plane, or take a direction with zero image if the map is
not injective. Suppose every such charge satisfies $f=0$.
Choose one over a number field and reduce projectively at a prime
over $p$. Use a primitive representative of $f$.

Over the cubic residue extension, the three embeddings of the
cubic field diagonalize the first three rows by constant row and
column changes. The new charge coordinates
$\lambda_1,\lambda_2,\lambda_3$ are the three evaluations of
$q$. Frobenius permutes them cyclically, so all three coefficients
of $f$ are nonzero in this basis. The extra row
$(h_1,h_2,h_3)$ is likewise cyclically conjugate, since the
column change uses the same three embeddings. Subtract the
diagonal entries of this row using the diagonal rows. This
operation respects conjugation. At least one off-diagonal entry
is nonzero, hence each $h_i$ is a nonzero linear combination of
the other two variables.

At the reduced point precisely one $\lambda_i$ is zero, since
we have both a rank drop and $f=0$. There $h_i$ must vanish,
forcing both its coefficients to be nonzero. Thus all six
off-diagonal coefficients are nonzero. But now at $(0,0,1)$
the third and fourth rows are independent, and $f\ne0$.
The minors on rows $(1,3,4)$ and $(2,3,4)$ have independent
linear terms in $\lambda_1,\lambda_2$. Lift all constant basis
changes to units over the unramified cubic extension of the
$p$-adic numbers. Hensel's lemma lifts this point, keeping
$\lambda_3=1$ and the third and fourth rows independent. The two
vanishing minors force the entire rank drop off $f=0$.
A polynomial system over the rationals with such a solution
has a solution over the algebraic numbers as well, by adjoining
an inverse of $f$ and applying the Nullstellensatz. This is the
required contradiction.

## Real and complex minima

Suppose four readings work. By constant row operations retain
only the fourth high entry. The first three rows give a three by
three matrix on the two low columns and the bare column. It
must be invertible off $f=0$, and have rank at least two
everywhere on the projective line $f=0$.

Over the complex numbers the homogeneous cubic determinant
vanishes on that line, since it has no other projective zeros.
The kernel on the line is generated by the homogeneous entries
of a nonzero adjugate column after cancelling their common
polynomial factor. These entries have no simultaneous projective
zero on the line. The fourth row applied to this vector gives
a homogeneous polynomial of strictly positive degree in two
variables, which has a projective zero. This contradicts the
required rank. Over the reals a positive determinant
$f_0 f_2-f_1^2$ already excludes four readings even with the
bare column supplied by the [binary criterion](z5_mixed.md).

Over the complex numbers, or over the reals with negative
determinant, change the two binary variables so that $f=B$
up to scale. This is possible because the quadratic on squares
$f((s u+t v)^2)$ has two distinct roots over the given field.
Use their two independent linear forms as the new variables.
The two low columns undergo an invertible constant change and
the four multiplication rows can be changed by an invertible
matrix accordingly.

For the complex upper bound take all four multiplication rows
and the bare column $(B,0,C,0)^{\mathsf T}$. The three columns
are independent for $B\ne0$. Indeed if the bare column is
$sX+tY$, its first coordinate gives $sA=B$, hence $sA\ne0$.
If $C\ne0$, its last coordinate gives $t=0$ and the second
fails. If $C=0$, its third coordinate gives $t=0$ and the
second again fails. On $B=0$ the only rank-two directions are
the $A$ and $C$ axes. Choose the fifth, high, reading with
bare component avoiding the two forbidden values there.

For the indefinite real case take the first three multiplication
rows, prescribing the bare column $(B,-C,B)^{\mathsf T}$.
With low columns first their determinant is $B(A^2+B^2)$.
On $B=0$ these rows have rank two with kernel $(0,C,A)$.
Take a high row and add multiplication rows so its second low
entry is $C$. Prescribe bare entry $A$ there. The kernel is
detected by $C^2+A^2$, proving four suffice.

For a real upper bound valid for **either** determinant sign,
write $(A,B,C)=(z-y/2,x/2,z)$. The row operation sending
$(w_1,w_2,w_3,w_4)$ to
$(w_3-w_2/2,w_1/2+w_4,w_3,w_4)$ carries the columns
$$
 (x,y,z,0),\qquad(-y,x,x/2,z)
$$
to $X,Y$. Take the bare column before this same operation to
be $(-z,0,x,-y)$. With the $x/2$ in the second column replaced
by zero the three columns are mutually orthogonal with common
length $\sqrt{x^2+y^2+z^2}$. The perturbation has at most half
that operator norm, so the columns remain independent. One
high row completes the five readings.

## Replay

~~~sh
archive=$(mktemp -d)
for j in 178 179 180
do
  python3 -B z5_first.py "$j" --archive "$archive/$j" | cmp - "current_$j.json"
done
python3 -B v7_triangles.py | cmp - v7_triangles.json
~~~
