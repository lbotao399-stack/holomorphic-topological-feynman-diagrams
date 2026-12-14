# Nine double subdivisions on the side edges

Suppress the four bivalent vertices $8,9,10,11$ in the
[historical bulk-three list](../fiveloop/enum_d3.json).
Among the 136 graphs with core `V8_1` there are two disjoint
triangles. Require one subdivision on each triangle and
both other subdivisions on a **single edge from a triangle
to a vertex outside both triangles**. Thus the edge joining
the two triangles and the edge joining the two remaining
vertices are excluded. This condition selects exactly

[82](current_82.json), [83](../bulk3-star/graph_083.json),
[84](current_84.json), [94](../bulk3-star/graph_094.json),
[95](current_95.json), [96](current_96.json),
[144](current_144.json), [170](current_170.json) and
[185](current_185.json).

Use the coefficient vectors in order $1,\zeta(3),\zeta(5),
\zeta(3)^2,\zeta(7)$. All ranks refer to this formal
coefficient space, without any assertion of numerical
independence. A graph has a nonzero balanced charge
$(a,b,c,-a-b-c)$ in vertex order $8,9,10,11$.
One reading is one signed first current on an original edge,
or a fixed linear combination of those currents when stated.
We give three sharp results. No bare row is supplied.

* For a common direction, **any seven of the nine graphs,
  using any one common edge index**, give rank five over
  every characteristic-zero field. Even six arbitrary real
  readings cannot do this for all real directions.
* For independently arbitrary directions the exact criterion
  on the number of readings available from each graph is
  given below over the complex numbers. Every successful
  budget is realized by prefixes of the same six original
  labels $0,1,3,7,11,5$ over every characteristic-zero field.
* For the incidence construction at arbitrary word length,
  allow only graphs on which the chosen common label set
  permits padding by a unit. **Six labels** are minimal for
  simultaneous rank five with independent directions over
  every characteristic-zero field. Exactly **80** six-sets
  work over the reals or the complex numbers, and each of
  these works over every characteristic-zero field.

## Computing the remaining tensors

The first tensors at 84, 170, 185 use [the original current
calculation](z5_first.md) with one trivalent elimination and
[paired angular reduction](path_bare.md). Use the original
orientations throughout. The 36 conservation equations have
rank 33. Edge 15 on 84 and 185 runs $10\to11$ and gives
$F_{47}=3K/8$ in the direct dipole. On 170 it runs $8\to9$,
giving $F_{45}=F_{46}+3K/8$. Here $K$ denotes the bare
coefficient and $F_{3e+i}$ is the current on label $e$ for
the injection at $8+i$ against 11. Each graph therefore
requires fourteen integrations at denominator nine.

| Graph | Elimination | Remaining core | Scalar terms | Angular rows | Positive | Negative |
|---|---:|---|---:|---:|---:|---:|
|84|0|V7_0|715425|341467|25|23|
|170|5|V7_2|1787882|250470|15|33|
|185|2|V7_2|823454|251228|26|22|

The last two columns use the real Euler enclosures on the
48 reconstructed first coefficients in each tensor.
The [calculation](v7_spokes.py) takes all nine historical
tensors and checks conservation at every vertex coefficient
by coefficient, also at the source labels. It records the
rank of the $16$ by $15$ matrix of the three charge rows
on each edge, and the rank of the $48$ by $5$ coefficient
matrix. These ranks are $(8,5)$ on seven graphs, $(7,4)$
on 83 and $(8,3)$ on 94. Both 83 and 94 miss the fourth
coefficient identically.

## One common charge

Fix an edge label and seven graphs. The 21 maximal minors
of the resulting seven by five matrix are ternary quintics.
Evaluate all 21 at
$$
              (1,i,j),\qquad i,j\ge0,\quad i+j\le5
$$
with integer $i,j$. The [determinants](v7_spokes.json)
of the square evaluation matrices are nonzero modulo
$2147483647$ for all $16\binom97=576$ choices. Each source
denominator is invertible there. Hence these quintics form
a basis, so at a common nonzero direction the matrix always
has rank five.

Here is the sharp real lower bound. Six rows would constitute
six real bilinear forms on three charge coordinates and five
coordinates of an annihilating functional. They have a
simultaneous zero in $\mathbb{RP}^2\times\mathbb{RP}^4$.
Indeed six generic such forms have exactly fifteen simple
complex common zeros. For a direct count start with six
products of a linear form in each group in general position.
Choose any two to vanish on the first side, forcing the
remaining four on the second. This gives $\binom62=15$
distinct simple zeros. No other assignments are possible.
The locus with a nontransverse common zero is algebraic
closed by projective elimination of the variables, and
omits this example. Off it the number is locally constant
by the implicit function theorem and compactness. Restrict
to the line joining an arbitrary system to the example.
Only finitely many parameters are exceptional, and the
complement in the complex parameter line is connected.
Thus arbitrarily nearby real systems have fifteen simple
complex zeros, hence a real one by conjugation. Compactness
of the real product proves the claim for the given system.
Fewer rows can be padded by zero forms. The argument includes
arbitrary real mixtures across graphs.

## Independently variable charges

Let $k_i$ be the number of readings allowed from graph $i$,
and set
$$
 c_i=\min\big(\max(k_i-2,0),\, b_i\big),\qquad
 b_i=\begin{cases}3&i=83,94,\\4&\text{otherwise}.\end{cases}
$$
The criterion for uniform rank five over the algebraic closure is
$$
                 \sum_i c_i\ge5,\qquad
                 c_i>0\ \text{for some }i\notin\{83,94\}.           \tag{1}
$$

For necessity take a functional on the five coefficients,
up to scale. After applying it to each of the $k_i$ readings
the remaining $k_i$ by three matrix is linear in this
functional. A nonzero charge killing all these readings
exists exactly when the matrix has rank below three. For
at most two rows this condition is automatic. In general
the locus has codimension at most $k_i-2$ whenever the
latter is at most four. Indeed in the affine space of
matrices of this size rank at most two has codimension
$k_i-2$ by the rank-two factorization. Intersecting with
a linear image costs at most that codimension in the image,
and one then takes its inverse image. These are homogeneous
cones through the origin.

There is also a uniform bound using all readings. For a
functional vanishing on $K$, conservation gives three
independent row relations on the matrix of charges, in
addition to the constant row relations already present.
Indeed the signed sums of incident rows at $8,9,10$ before
specializing the functional are the three coordinate
directions times $K\ne0$. Thus on 83 at most $7-3=4$
effective rows remain. The codimension bound there is at
most $1+(4-2)=3$. On 94 every functional killing its
three-channel span works, also giving a bound of three.
On the seven other graphs at most $8-3=5$ effective rows
remain, giving $1+(5-2)=4$. If the sum in (1) is below
five the affine intersection dimension is positive,
hence yields a common nonzero functional. Each charge
can be chosen independently in its kernel. The missing
fourth coefficient of 83 and 94 proves the other condition.

For sufficiency reduce a successful budget to total
$\sum_i c_i=5$, retaining an active graph outside 83 and
94. This is possible by reducing other entries first.
Use the first $c_i+2$ indices of $0,1,3,7,11,5$ when
$c_i>0$. In decreasing order of positive reading counts
the possibilities and their number of assignments to
specific graphs are as follows.

| Readings | Assignments | Degree tested | Monomials |
|---|---:|---:|---:|
|6,3|56|5|126|
|5,4|70|5|126|
|5,3,3|252|7|330|
|4,4,3|252|7|330|
|4,3,3,3|504|9|715|
|3,3,3,3,3|126|11|1365|

For each assignment take all three-row minors in the
functional coordinates. They are cubic. The replay checks
that their monomial multiples span the entire indicated
degree modulo the same prime. This suffices in characteristic
zero by the nonvanishing of a rational minor. In the last
line it is enough to take a square submatrix. Order the
graphs by increasing index, moving 94 first and 83 last
if present. For each monomial of degree eleven choose its
first variable with exponent at least three. Replace that
cube by the cubic from the correspondingly ordered graph.
The resulting 1,365 polynomials give a nonsingular matrix
in each of the 126 cases. Its determinants are in the
receipt. This proves (1).

## Units from conservation and longer words

For each selected set of common original labels, retain a
graph if and only if deletion of those edges separates all
four sources into distinct connected components. This is
the incidence criterion: a linear combination of the
retained measurements from a vertex potential must have
that potential constant on each component of the complement.
Its value on the flow is the sum of charges times their
potentials. Thus for each nonzero charge one can obtain a
constant unit with the selected labels precisely under the
stated separation condition. This is the scope of the
minimality result for longer words.

For sets of size five at most four graphs can be used.
A nonzero functional killing all their bare rows therefore
exists over the original field. For each graph and any
such functional the selected matrix of three charge columns
has rank at most two. Indeed there are at least three
independent cut relations by separation, since their images
before killing the bare row are three independent linear
functions of charge times the bare row. This provides a
charge giving zero for the functional on each graph.
The same lower bound applies to fewer labels by enlargement.

For six labels the exact distribution is

| Number of usable graphs | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sets |7604|269|55|43|17|13|6|1|

For each usable graph a functional killing all selected
readings for any nonzero charge must annihilate the bare
row. At five or more graphs the bare rows already span
all five channels. At four they have rank four and on their
one-dimensional annihilator at least one graph gives a
matrix of rank three. At three the annihilator has dimension
two. Substitute the two basis directions with coefficients
$(1,t)$ in every three-row minor. Four values $t=0,1,2,3$
interpolate the binary cubics. Their products with the
three quadratic monomials span every binary quintic in
each of the 43 cases. Thus at least three usable graphs
always suffice. The counts give $43+17+13+6+1=80$.

With only one or two usable graphs a common nonzero
functional killing the bare rows ranges over a vector
space of dimension at least three. The selected rows
modulo a bare row have at most three independent members
by the cut argument. For each graph the failure test is
therefore at most one homogeneous cubic. Two odd cubics in
three variables have a common nonzero real zero by the
real lower-bound argument above applied to two degree-three
equations on the plane. Explicitly the starting products
of three lines each give nine simple intersections, odd
under conjugation. Over the complex numbers existence also
follows by dimension. This proves the stated sharp count.

At any positive word length keep one first reading and
multiply by the units provided by conservation for all
remaining positions. Each resulting word is a linear
combination of words on the same labels, with repetitions
allowed. This proves the upper bound for arbitrary lists
of nonzero balanced charges even when the lists differ
between graphs. The lower bound is for the construction
that works from length one and requires this incidence
padding on the graphs it uses.

## Replay

For the three new graphs a fresh archive is obtained with
the same driver used by the [triangle calculation](v7_triangles.md).
With a separate destination for each index the following
also verifies a prior archive, accepting losslessly compressed
scalar and angular tables in the last step.

~~~sh
for i in 84 170 185
do
    python3 -B z5_first.py "$i" --archive "/tmp/htf$i" | cmp - "current_$i.json"
    python3 -B v7_spokes.py --archive /tmp --graph "$i" | cmp - "current_$i.json"
done
python3 -B v7_spokes.py | cmp - v7_spokes.json
~~~

The first command inside the loop is for fresh destinations.
The second reassembles the tensors from all 42 signed scalar
and angular hashes, the Euler results, the adjacent charge
formula and the conservation systems. The last command
uses only the repository files.
