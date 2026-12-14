# Three first tensors and 499 independent septic fields

[Graph 81](current_81.json) · [Graph 87](z5_87.md) ·
[Graph 112](z5_112.md) · [Tests](direct_three.py) ·
[Exact data](direct_three.json)

Use the same original labels on all three graphs. In each graph
choose an independent nonzero charge $(a,b,c,-a-b-c)$ on vertices
$8,9,10,11$. The task is to recover the span of all the first
readings pooled across the three graphs. Use formal coefficients in
the order $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$. Call the first
three coordinates low and the last two high. A graph is active
if its own $a$ is nonzero. The full span has dimension three plus
the smaller of two and the number of active graphs.

| Bare values supplied | Minimum over the rationals | Minimum over the reals or algebraic closure | Labels attaining the real minimum |
|---|---:|---:|---|
| None | 3 or 4 | 4 | $0,1,3,10$ |
| Only 81 or only 87 | 3 | 4 | $0,1,3,10$ |
| Only 112 | 3 | 3 | $4,6,10$ |
| Any two | 3 | 3 | $0,1,10$ |
| All three | 1 | 1 | $10$ |

With only 81 or only 87 supplied, the rational witness is
$0,1,10$. Exactly **198** common triples preserve the full span
for rational charges regardless of which single bare value is
supplied. Each works over every number field of degree indivisible
by seven. On arbitrary charges over the algebraic closure, at
most **seven** of the $3\cdot198$ tests can fail simultaneously.
Seven failures occur already over the reals. If any two charge
directions coincide, all 594 tests succeed.

## Graph 81

Order the three injections at $8,9,10$ against 11 on each of the
sixteen edges, starting at slot zero. The original signed numerator
has 74,593 terms. The 36 incidence equations have rank 33. Slot 47
is the current on $10\to11$ under the direct dipole, of average
$3/8$ by the [direct law](chain_omissions.md). Integrate slots
$18$ through $23$, $36$ through $38$ and $42$ through $46$ using
the [first transfer](z5_first.md). The series reduction followed by
the star at 0 ends on `V7_0`. At power nine the fourteen integrals
have 2,928,625 scalar terms in total. [Distance coordinates](paired_basis.md)
give 195,698 plane terms. The [angular integral](README.md) has
no surviving diagonal term in any slot. Rational Euler intervals
certify 28 positive and 20 negative first entries.

For each graph its bare row $K_i$ has both high entries zero.
The three low parts of the bare rows are independent. When all
labels are available, each graph supplies its own bare row by
a conservation sum at a site of nonzero charge. On labels
$0,1,3,7$ of each graph the high entries vanish. Clear the first
coordinate by that bare row. The six two-row determinants on the
next two columns span all ternary quadratics, as checked in the
receipt. Hence all low rows are present for every nonzero charge.

In graph $i$ the high coordinates of its sixteen readings are
$a c_i(r_i,1)$, where $c_i$ is the column of $\zeta(7)$
coefficients at unit injection at 8. The exact support and slopes
are as follows.

| $i$ | Nonzero labels of $c_i$ | $r_i$ |
|---:|---|---:|
| 81 | $10,11,12,13,15$ | $1748/1769145$ |
| 87 | $10,11,12,14,15$ | $1676/241815$ |
| 112 | $10,11,13,14,15$ | $-9724/1131165$ |

This proves the full rank formula. A label set missing the high
support of one graph fails by activating only that graph. This
excludes 255 of the 560 triples and leaves exactly the labels
$10,11,15$ for the one-label case with all bare values.

## A common functional

Assume that the label set meets each high support. Any functional
annihilating the chosen rows and having zero low part then annihilates
the full span. Failure is therefore equivalent to an annihilating
functional with nonzero low part $h$. Require $h\cdot K_i=0$
at every supplied bare value, using only the three low coordinates
of $K_i$ in this dot product. Write $(u,v)$ for the high part.

For each graph, pair $h$ with the low parts of the selected rows
at the three unit injections, giving columns $A_i,B_i,C_i$.
Restrict $c_i$ to the same rows. The equations on the charge
have matrix
$$
       [A_i+(r_i u+v)c_i,\ B_i,\ C_i].
$$
One can choose any nonzero vector in its kernel, independently in
each graph. With at most two rows and fewer than three bare values
a nonzero $h$ is always available and all three kernels exist.
Conversely the first three labels $0,1,3$ require the three
determinants $\det[A_i,B_i,C_i]$ to vanish. Their degree-seven
multiples span all 36 monomials modulo $1000000007$ and hence
over the rationals. Thus $0,1,3,10$ work over every
characteristic-zero field.

For a triple put
$$
 F_i=\det[A_i,B_i,C_i],\qquad D_i=\det[c_i,B_i,C_i].
$$
In cyclic order $81,87,112$ form the homogeneous septic
$$
 M(h)=\sum_{(i,j,k)\ \mathrm{cyclic}}
       (r_j-r_k)F_i D_jD_k .
$$
Solving $F_i+D_i(r_i u+v)=0$ for $u,v$ is equivalent to
$$
       M=0,\qquad F_i=0\quad\text{whenever }D_i=0.
$$
Indeed if all $D_i$ are nonzero there is a single consistency
equation because the slopes are distinct. Otherwise at most
two nontrivial equations remain.

With two supplied bare values $h$ is fixed up to scaling by
their cross product. The triple $0,1,10$ passes for each of the
three choices. Without any bare value the test uses the
following rational choices of $h$ in order.

| Choice | Newly excluded triples |
|---|---:|
| $(1,2,3)$ | 8 |
| $K_{81}\times(2,3,5)$ | 48 |
| $K_{87}\times(2,3,5)$ | 27 |
| $K_{112}\times(2,3,5)$ | 21 |
| $K_{81}\times K_{87}$ | 3 |

The remaining 198 have a degree-seven restriction on
$(2+3t,3+5t,5+11t)$ coprime to the product of the three
$D_i$. Hence each has a real failure. Their ternary septics give
**167 distinct smooth plane curves** up to scalar. Indeed for
each, degree-sixteen multiples of the three partial derivatives
span all 153 monomials modulo the same prime. The normalized
coefficient lists are compared over the rationals. The existence
of rational failures on these curves without supplied bare values
is left open.

## Restriction to a supplied bare row

With one supplied $K$ parameterize its perpendicular line by
$$
 h(t)=K\times(1,0,0)+t\,K\times(0,1,0).
$$
Check the point at infinity separately. In the finite chart
take the gcd of $M$ with every $F_i$ for which $D_i$ vanishes
identically. If this is the zero polynomial a generic rational
parameter works for failure. Otherwise take the squarefree part,
then remove roots at which some $D_i$ vanishes without its $F_i$.
For a current squarefree polynomial $f$, this amounts to dividing
by $w/\gcd(w,F_i)$ where $w=\gcd(f,D_i)$.

For each of the 198 sets above the result on every line is an
irreducible septic of full degree, with no discarded roots and no
failure at infinity. For the other 107 sets meeting all high
supports there is a rational failure apart from exactly three
cases. With $K_{112}$ supplied, $4,6,j$ for $j=10,11,15$
have no failure even over the algebraic closure. This proves
the minimum table.

## Fields and simultaneous failures

The 594 septics yield 499 distinct primitive polynomials, with
positive leading coefficient. For every one, the
[receipt](direct_three.json) gives good primes detecting
a seven-cycle, a six-cycle, and an element whose only even cycle
is a transposition. The first two give double transitivity and
an odd power of the third gives a transposition. The group is
therefore $S_7$. The sign characters of the 499 discriminants
at the listed primes have binary rank 499. The
[sign-field argument](unit_148.md) gives joint splitting group
$S_7^{499}$. Sturm division gives 20, 214, 219, 46 polynomials
with respectively 1, 3, 5, 7 real roots.

Each root has $D_i\ne0$ for every graph. Thus each charge is
unique up to scale and has $a\ne0$. Setting $a=1$, its other
two entries are
$$
 (b,c)=-\frac{1}{D_i}
     \left(\det[c_i,A_i,C_i],\det[c_i,B_i,A_i]\right).
$$
The numerators and denominators have degree at most two.
For every test at least one ratio per graph is nonconstant.
It cannot take a rational value at a degree-seven root, so each
charge generates the whole root field. Cross multiplication
compares two such ratios using polynomials of degree at most four.
The receipt checks that the three charges within each test are
pairwise different as functions, hence also at each root. Tests
with identical primitive polynomials have identical charge
functions graph by graph.

Consequently the 499 classes yield $499\cdot7=3493$ different
failing assignments, of which 2079 are real. Indeed distinct
roots in a class give distinct charges by generation of the
root field. Different classes cannot share even one assigned
charge at the same graph by splitting-field independence.
There are 452 classes of size one, three of size two, 43 of
size three and one of size seven. The last has five real roots.
It consists of the seven triples
$$
 (1,5,10),(1,5,11),(1,6,10),(1,6,11),
 (1,10,11),(5,6,10),(5,6,11)
$$
with the bare value of 112. This proves sharpness.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 81 --archive "$archive/htf81" | cmp - current_81.json
python3 -B direct_three.py | cmp - direct_three.json
~~~
