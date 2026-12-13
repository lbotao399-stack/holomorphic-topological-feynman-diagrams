# Sharp period spaces on a single five-loop graph

Fix any of the 22 graphs of the [star calculation](README.md). Work at
rational balanced sources on the original four bivalent vertices, with
zero sources elsewhere. For each holomorphic index $a$, write
$$
 v_a=(\lambda_8^a,\lambda_9^a,\lambda_{10}^a)^{\mathsf T}.
$$
The source at 11 is minus their vertex sum. Assume the $3\times3$
matrix with columns $v_1,v_2,v_3$ is invertible. For a singular frame
the entire density vanishes by the determinant factor.

## Result

For each graph consider positive current moments, allowing repeated
original edges. For **every fixed positive word length**, their rational
span as the edges and holomorphic indices vary is precisely

| Terminal in the calculation | Generators |
|---|---|
| Four-spoke wheel, dual prism, complete graph on five vertices | $1,\zeta(3),\zeta(5)$ |
| Five-spoke wheel | $1,\zeta(3),\zeta(5),\zeta(7)$ |

The result includes the graphs whose bare kernels vanish. It makes no
claim of rational independence of the generators. For a fixed ordered
list of holomorphic indices it suffices that the rational span of the
columns $v_a$ appearing in the list contain one direction of full rank
in the classification below. In particular a **single frame**, with
columns $(1,2,3),(1,3,2),(2,1,3)$ and determinant $-6$, gives the full
space on each graph for every prescribed index list. Only the edge
words vary in this last assertion.

## All-order inclusion

First eliminate the four bivalent vertices in the original current
form. At a sourced bivalent vertex the neighbouring currents differ
by its injection and the split resistances distribute that injection
to its two neighbours with polynomial weights. The star centers in
the table touch none of the split chains. They remain unsourced.
Eliminate their stars by the positive star–triangle map. Their
original currents are signed sums of triangle currents. Integrate the
parallel shares on the resulting graph. The centers are independent,
so the moves can be performed in the displayed order.

This is precisely the situation of the [polynomial transfer
proof](../twistor-completion/transfer.md). Its calculation of the wedge
of fifteen original chord-current differentials uses the number of
edges and loop rank, independent of the twistor support. For each
inserted edge, the tree-flow identity contributes one more terminal
tree probability with a polynomial in the shares. The affinely
independent trees in the logarithmic derivative determinant give a
strict power-counting inequality on every proper nonempty subset.
Indeed their omitted-edge vectors lie in the constant-sum hyperplane,
and summing the coordinates in a proper nonempty subset is nonconstant
on that hyperplane. At least one selected tree therefore exceeds the
cycle-rank lower bound on the subset. This argument applies to the
two non-wheel terminals as well. Each scalar term is individually
convergent, with positive integer indices, and each share integral is
a rational simplex moment.

Apply the [integer wheel formula](../twistor-wheel-periods/README.md)
on the two wheels. For the dual prism, in logarithmic projective
coordinates invert each resistance. Under the tree complement
bijection the Kirchhoff polynomial becomes the prism polynomial
divided by the product of all the new resistances, taking each
exponent $a_e$ at pole $q$ to $q-a_e$. All transformed exponents
are positive by strict power counting on edge complements. This
is an honest change of variables on the positive cone. The
[three-loop cut and dimension argument](../k5-boundary/four_dimensions.md)
and its [uniform certificate](../k5-boundary/uniform-certificate/README.md)
give the asserted space on the prism and complete graph.

## Recovering the periods from the first moments

Write the stored row of rational period coefficients on edge $e$
and source slot $j$ as $C_{ej}$. At a vector $v=(x,y,z)^{\mathsf T}$
the sixteen rows of the matrix under study are
$$
 M_e(v)=xC_{e0}+yC_{e1}+zC_{e2}.
$$
At $v=v_a$, multiplying by the column of period generators and by
the fifth power of the source determinant gives the original first
moment. An invertible square submatrix therefore recovers all
generators by rational combinations of physical values. Throughout
this proof **rank** means the rank of this rational coefficient
matrix. A rank drop describes this representation. It need not prove
a strict drop in the span of real numbers.

For any word of positive length, keep one place as the free edge.
At every other place with index $b$, choose a bivalent vertex with
nonzero $b$-component of its source. Sum over the incident edges,
with sign positive on outgoing edges and negative on incoming ones.
Kirchhoff conservation gives the first moment on the free edge
multiplied by the product of these nonzero injections. The computation
is pointwise before integration. Hence the word span contains first
moments for **each** appearing index and therefore, by linearity, for
every rational combination of their source columns. With all indices
allowed this gives the common direction $(1,2,3)$. The
[receipt](period_rank.json) gives a set of original edges with an
exact nonzero determinant for this direction on each graph.

## Rational directions at the exceptional graphs

Use homogeneous coordinates $[x:y:z]$ for a nonzero vector up to
common rational scaling. The following loci concern the original
first moments with one fixed free holomorphic index. The other fifteen
graphs have full rank in every nonzero rational direction.

* **110.** The rank is three on $2x+y+z=0$ except at $[0:1:-1]$,
  where it is two. Elsewhere it is four.
* **125.** The rank is three on $2x+y+z=0$, two at $[1:0:0]$
  and four elsewhere.
* **128.** The rank is two at $[0:-1:1]$ and
  $[27869530:-18594617:18594617]$, and three elsewhere.
* **137.** The rank is three on $y+z=0$ and at $[1:-1:-1]$.
  Elsewhere it is four.
* **218.** The rank is two on the conic below and three elsewhere.
* **242.** The rank is two at $[1:-1:0]$ and three elsewhere over
  the rationals.
* **243.** The rank is two at $[0:0:1]$ and on the line
  $x+y+2z=0$ except at $[1:-1:0]$ and $[1:1:-1]$, where it is one.
  It is three elsewhere.

The conic for graph 218 has equation
$$
\begin{aligned}
0={}&844181044882929603 x^2 +1094042894183184810 xy\\
 &-229573171013940825 xz+60549265175141100 y^2
       +887100832070401160 yz .
\end{aligned}
$$
The determinant of its Hessian is
$-1780648964292855671120776437201131708573095969312308600$.
It has no line component. For 128, 218 and 242 every word using
two or more distinct indices consequently recovers the full period
space. Indeed two independent vectors generate a projective line
and its rational points cannot all lie in a finite set or a smooth conic.

For 110, 125, 137 and 243 the same reasoning applies unless all
appearing columns lie on the exceptional line. When two independent
columns do lie on that line, stack their two first-moment matrices
vertically. The space of rows is unchanged by an invertible change
of the pair. Use $(1,0,-2),(0,1,-1)$ on 110 and 125, $(1,0,0),(0,1,-1)$
on 137, and $(1,-1,0),(1,1,-1)$ on 243. The
[independent elimination](../../../notes/reviews/2026-12-13-bulk3-ranks.md)
gives respective ranks $4,4,4,2$. Hence **every list with two or more
distinct indices** suffices on 21 graphs. For 243 only a list confined to
two indices on $x+y+2z=0$ escapes this mixed-index argument. Higher moments
in that case could still recover the third generator.

## Exact verification of the rank loci

The [program](period_rank.py) attempts a finite-field certificate first.
All entries must have denominators invertible at the chosen prime.
A rational rank failure would make every maximal minor vanish at a
primitive integral vector, and hence at a nonzero vector modulo that
prime. Testing the $p^2+p+1$ projective points therefore proves that
no rational exception exists whenever all tests have full rank.

For the exceptional graphs the program concatenates the three
coefficient slices horizontally and performs rational elementary
row operations. This single row reduction is valid simultaneously
for every specialization. For each size it computes all minors and
takes the row span of their coefficients in the homogeneous monomial
basis. If this is the full space, the minors have no common projective
zero. Otherwise it computes lexicographic Gröbner bases on $x=1$
and $x=0,y=1$, then tests $[0:0:1]$. The receipt contains the
reduced equations and generators for each nontrivial locus.

For instance on the chart $x=1$ of graph 242 the last equation is
$$
 z(609644414366080875 z^3+1949853722362525575 z^2
     -3460240305958916990 z-275883806594585912)=0 .
$$
The cubic has leading coefficient prime to 59 and has no root modulo
59. A rational root would have denominator prime to 59, a contradiction.
The remaining equation gives $y=-1$ at $z=0$. The other two charts
are empty. The smaller minors span all six quadratic monomials.

Run the following in this directory after the [coefficient checks](README.md).

~~~sh
python -B period_rank.py | diff - period_rank.json
~~~
