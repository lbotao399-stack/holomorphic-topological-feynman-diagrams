# All three rank coefficients in initialized ordinary differential functions

The [paired detector](../paired/README.md) and its
[simultaneous subtraction](shift.md) admit a common evaluation on
25 cotree polytopes. All four positions are integrated. Each of
the 25 ordinary differential systems starts with specified
polynomials in $\pi,\log2,\zeta(3),\zeta(5),\zeta(7),\zeta(9),\zeta(11)$.
There are no unknown initial periods. The rank dependence is
only in the rational output rows. This is one exact special-function
representation of the remaining constants. The size in §4 is
large. The computations here concern the signed position integrals,
the subdivision sizes, an extremal coefficient of one full numerator
and a rigorous initial-value control. We have not continued the
25 systems to the physical point numerically or simplified their
connection values to named constants.

## 1. Combined answer

Write $N$ for matrix size. In the convention of the
[original sixth-order cubic](../paired/README.md), the coefficient
after removing the common scale, sixth determinant power and
commutator trace is
$$
                   -1/720+c_2 N^2+c_4 N^4+c_6 N^6.
$$
Use the three literal vectors under [finite](periods.json).
Their basis, in order, is
$$
     1,\quad\pi^2,\quad\zeta(3),\quad\pi^2\log2,\quad
     4\beta(4)+\pi^2\beta(2)/6,\quad\pi^4,\qquad
     \beta(d)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^d}.
$$
Denote their evaluations by $F_j$ for $j=2,4,6$. They include
the [previously integrated blocks](../bipartite/README.md).
The remaining data are the rows $[i,w,q]$ of
[smaller.jsonl](smaller.jsonl) with graph indices $59,286,383$
removed. In each $q$ use the recorded pairs of rank power
and rational coefficient, with absent entries zero. Write
$q_j(i,w)$ for these coefficients, and $g(i)$ for the zero-based
core index of graph $i$ in the [census](../census/graphs_10.json).
Thus $g(i)$ indexes 25 different cores on this list, 14 simple
and 11 with a single double edge.

Use $P_{i,w}$ from §2, a homogeneous polynomial of degree
30 in fifteen core lengths. For each core $g$ and power $j$ form
$$
              P_{g,j}=\sum_{i,w:\,g(i)=g}q_j(i,w)P_{i,w}.
$$
To specify the required ordinary differential functions, take
the [initialized equation](../../../circuit-general/rational-pole-closure/initial.md)
on the 15 edges of $g$ with the
[integer heights](../../../circuit-general/rational-pole-closure/seeds.md#splitting-in-the-order-of-coordinates)
given by (1) at that link. Use pole congruent to $1/2$ modulo
one and integral edge powers. Write $Y_g(t)$ for its solution
and $L_{g,a}(t)$ for the row lowering the point
$(15/2,a_0,\ldots,a_{13})$ to the boxes, including removal of the
scale $t^{2h}$ for this point. If a deterministic choice is
wanted, enumerate the perturbation directions in the negative
open cone by increasing integer sup norm and lexicographic order,
taking the first admissible direction, and in each lowering
choose the first eligible column. The dimensions and starting
constants are described in §4.

The answer is the constant Laurent coefficient at one
$$
 \boxed{\displaystyle
 c_j=F_j+\pi^{-3}\sum_g [(t-1)^0]\!
   \left[\left(\sum_{a} [T^{a-\mathbf 1}]P_{g,j}\ L_{g,a}(t)\right)
       Y_g(t)\right].}                                                        \tag{1}
$$
Here the Laurent coefficient encloses the row **times** its
solution. The inner sum uses only nonzero coefficients, with
$\sum a_e=45$ and $1\le a_e\le7$. This formula takes the branch
continued from positive $t$ near zero in the specified sector.
Each system serves all placements on that core at once.
The factor $\pi^{-3}$ is the geometric normalization after
the [heat and Wick signs](../k4/original.md#wick-sign-colour-and-determining-divisor).
Both the detector divisor two and all automorphism and
permutation weights are already in $q_j$.
The shifted finite rows are checked by redoing
$w_2-13w_0/6-w_3-20w_5$ on the three sets of previously
integrated [trace data](../aligned/evaluate.json), including
[the unaligned](../unaligned/evaluate.json) and
[bipartite](../bipartite/evaluate.json) contributions.
No three-point detector is added to (1).

## 2. Rational construction of the output

Direct each core edge in census chain order, from the first
vertex of its path to the last. Core labels are $0,\ldots,14$.
Use positive totals $T_e$ with section $T_{14}=1$.
On each chain the position of a mark is the fraction of the
length **after** that mark. These fractions decrease along
the chain. Let $m_e$ be the number on edge $e$.
For the four positions in slot order, assign the momenta
$$
                  (1,0),(-1,0),(0,1),(0,-1)
$$
according to the word $w$ in the stream. In each coordinate
there are two opposite insertions. Write their two ordered
edge lists as $X,Y$ and take each in slot order. On this stream
each list has two distinct edges in increasing order. They may
overlap one another. Reversing the two signs simultaneously
in one coordinate preserves its block of six rows, so use
positive followed by negative on each list.

Choose any integral cycle basis $C$ on the core, writing $C_e$
for its columns. Duplicate each column on its original segments
to obtain $C_{\rm seg}$. With $B$ the grounded incidence on
the **nineteen** segments, oriented out minus in and with vertex
13 grounded, define
$$
 \sigma=
 \operatorname{sgn}\det\binom{B^{\mathsf T}}{C_{\rm seg}}\,
 (-1)^{\sum_e(14-e)m_e}\,
 \operatorname{sgn}(\text{slots of }X,\text{ slots of }Y).
$$
The determinant sign makes the original cycle basis positive,
since the three blocks change by the cube of a basis sign.
The middle sign moves all fraction differentials behind the
fifteen totals. The first column on each path varies its total.
The other columns are adjacent differences multiplied by the
total, with the negative entry first. The single-chain Jacobian
in this order is $T_e^{m_e}$, with positive sign by summing
the segment rows into the first. The final sign orders the four
position columns by coordinate. Omitting total 14 costs sign
$(-1)^{14}=1$ in the radial cofactor.

Write
$$
        M=C\operatorname{diag}(T)C^{\mathsf T},\quad U=\det M,
        \qquad J=C^{\mathsf T}\operatorname{adj}(M)C .
$$
For each of $X,Y$ use its own pair $e,f$ and fractions $s,t$.
On the ten core vertices place a positive charge $1-s$ at the
end of $e$ and $s$ at its start. Place the opposite charges
$-(1-t),-t$ at the end and start of $f$. With any routing $r$
of these charges, put
$$
          h=(U I-J\operatorname{diag}(T))r.
$$
Then $h/U$ is the path length average of the segment currents.
Indeed the current jumps by the prescribed source when crossing
a mark. Averaging assigns that source to the two ends with the
fractions above. The correction to $r$ enforces the voltage
equation without changing the charges. For $I$ an increasing
four-set define
$$
   A_I^X=\det C_{I,X}\prod_{e\in I}h_e
$$
with the columns in the displayed concatenation, and use the
other pair to define $A_I^Y$. Let $\mathcal M$ integrate the
four fractions by rational moments. A single mark of power
$i$ gives $1/(i+1)$. Two on the same edge with powers $i,j$
in path order give $1/((j+1)(i+j+2))$. Multiply independently
over edges.

For an increasing six-set $K$ let $W_K$ be $\det C_K$ times
the sum of $\prod_{\{a,b\}}J_{ab}$ over all fifteen pairings
of $K$. Sum over ordered partitions $(K,I,L)$ of the first
fourteen edges into increasing sets of sizes $6,4,4$. The exact
polynomial in (1), with homogeneity restoring the last variable,
is
$$
 \boxed{\displaystyle
 P_{i,w}(T)=
 \frac{-\sigma\prod_e T_e^{m_e}}{8 T_{14} U^6}
 \sum_{K,I,L}\operatorname{sgn}(K,I,L)\ W_K\
                       \mathcal M(A_I^X A_L^Y).}                     \tag{2}
$$
To check the signs, the curvature uses only total-length slots.
Its six-column minor has the paired Gaussian moment with no
pair signs, since each slot permutation occurs in the cycle
and exterior factors together. Each pair gives $-J_{ab}/(2U)$.
For the two momentum blocks the coefficient at $dT_e$ is
$C_e h_e/U$. The coefficient at a fraction variation is the
fixed jump times $T_e C_e$, since the ordinary variations of
adjacent segment lengths have opposite signs. Thus all four
fraction columns are forced. The two negative jumps cancel,
and moving the two $X$ tail columns past the four ordinary $Y$
columns costs even parity. The remaining powers of $U$ are
$U^{-5/2}$ from the common density, $U^{-3}$ from curvature,
$U^{-8}$ from the ordinary current columns and $U^{15/2}$
from clearing the scalar pole. This gives (2).

Polynomiality follows from the
[local inverse metric proof](../cartan/poles.md#a-local-bound-valid-at-every-even-loop-number),
directly on this contact with no inserted velocity column.
At a simple factor of $U$ the singular part of the inverse
metric has rank one modulo regular terms. Singular current
rows each consume one of six common one-forms $dM\,c$, and
singular curvature terms consume two, for the corresponding
vector $c$. Even the entirely regular curvature term consumes
one after changing the first row and column to $c$. Thus at
most five inverse factors survive in addition to $U^{-5/2}$.
No pole at $T_{14}=0$ remains since any other section gives
the same radial coefficient. Integrating the positions preserves
this polynomial, and its degree is $6(15/2)-15=30$.

Finally the
[absolute convergence estimate](../../../circuit-general/bulk-fourier/README.md#absolute-convergence-at-every-corner)
applies before the substitutions. The polynomial after position
integration is absolutely integrable against $U^{-15/2}$.
Consequently every collected monomial is individually convergent
by the [signed criterion](../../../circuit-general/rational-pole-closure/README.md#1-convergence-and-a-fixed-congruence-class).
This gives $0<a_e<15/2$ and the total power stated below (1).
The homogeneity of the logarithmic chart then identifies each
integral with exactly the initialized row in that equation.

## 3. Computed position integrals and a collected extremal term

At unit core lengths the [calculation](periods.py) uses integer
cycle minors, adjugates and moment matrices after clearing one
common denominator per pattern of coincidences. Every one of the
8,971 rows on 3,966 original graphs was integrated over all four
positions. Of these, 5,514 have all four marks on different
paths, 3,236 have a pair and two singles, and 221 have two
pairs. Exactly 4,287 values are negative, 355 vanish and 4,329
are positive **at this length assignment**. There are 8,925,
8,195 and 68 nonzero weights in the three columns. The
[table](periods.json) includes every combined unit-length
evaluation $P_{g,j}(\mathbf1)$ and the hashes of the individual
values. For instance on core 26 the three values are
$$
       \left(\frac{31610033762416}{675},
             \frac{85692813148}{25},-\frac{1022365984}{15}\right).
$$
An [independent calculation](../../../../notes/reviews/2026-12-14-periods.md)
uses direct exterior multiplication on nineteen segments and
interior cubature.

Here is a coefficient **after collection** on the same core.
In the sextic column the three terms are
$$
   -2P_{100,0231}+P_{101,0231}-P_{112,0312}.
$$
The four digits specify the assignment to slots $10,11,12,13$.
Set $T_j=x^{100^{p_j}}$ with
$$
       p=(12,0,5,11,3,14,1,10,2,13,7,4,9,8,6).
$$
The least power in $P_{26,6}$ has coefficient $-1/17280$
and is the image of the monomial with ordinary exponents
$$
        \nu=(0,4,4,0,5,0,4,0,5,0,4,3,0,0,1).                     \tag{3}
$$

For a direct certificate use the [first-term algorithm](leading.py).
In each $h_e$ take the least-cost tree with nonzero affine
current on $e$. Its value is the total charge on the tail
side after deleting $e$. In $J_{kl}$ take the least-cost five-set
$D$ for which
$$
                    \det C_{D,k}\det C_{D,l}\ne0.
$$
Indeed these are the coefficients by expanding the adjugate,
or by taking the linear term in
$\det(M+t C_l C_k^{\mathsf T})$ by minors. Each selected set
in these two steps is unique by the positional weights. Minimize
over pairings, then over partitions, summing **every tie** at
its candidate cost. The cost is still a valid lower bound
when this sum vanishes. Subtract six times the least cotree
cost and the cost of edge 14, and add the four marker costs.
The least cotree coefficient is one. The exact rows are

| Original index | Candidate cost | Tied partitions | Sum before the detector weight |
|---:|---:|---:|---:|
| 100 | 501050504020404 | 12 | 0 |
| 101 | 401040305050404 | 6 | $-1/17280$ |
| 112 | 501080304010404 | 32 | 0 |

Since all exponents of the polynomial have degree at most
six in each variable, the digits recover (3). A
[second certificate](../../../../notes/reviews/2026-12-14-chain-leading.md)
uses original-segment routing and singular adjugate evaluations.

## 4. System sizes and arithmetic at zero

The [graph construction](../../../circuit-general/rational-pole-closure/seeds.md)
gives determinant-one simplices. In each box, the positive
coordinates are ones and halves. The number of halves is odd,
and parity of all fifteen edge powers requires at least three.
Three such columns only cover nine edges. Hence at least four
positive coordinates are necessary, and the gamma expansions
need at most eleven derivatives. This proves the starting ring
stated above. Each system has dimension equal to the normalized
cotree volume, giving a **sufficient total size of 55,151,847,512**.
This is a bound for the displayed joint construction, with no
minimality assertion.

We computed the [volumes](cells.json) independently of that
choice of triangulation. Here are details of the
[subdivision recurrence](cells.py) which counts large numbers of
cells without constructing them. Complementation identifies
the tree and cotree polytopes with their affine lattices.
Work on the tree side. On $m$ edges pull the vertices in the
order of their tree edge lists, lexicographically. This means
coning the earliest tree $S_0$ to each facet missing it,
and recursively using the induced order on every facet. Stop
at a point. The first tree is given by greedily taking edges
in the fixed order without creating a cycle.

A singleton link or loop has volume one. With more edges use
connected graphic matroids, equivalently the nontrivial graphs
with neither loops nor a separating vertex, including parallel
bundles. Indeed the relation of membership in a common cycle,
closed transitively, gives the matroid components, with singleton
loops and bridges separated. In one block any incident pair lies
on a common cycle by connecting their other endpoints after
deleting the shared vertex. Each exchange within a cycle occurs
as a difference of trees after extending the cycle less one
edge to a tree. Therefore in general the dimension is $m$
minus the number of components, since each component has fixed
tree count and these differences span the independent
zero-sum spaces.

Write $r(L)$ for the forest rank of a nonempty proper edge set
$L$. The polytope has all its facet inequalities among
$y(L)\le r(L)$, with the total sum fixed. Indeed greedy orders
optimize every linear functional by telescoping along sorted
weight differences. Equality gives the product of the tree
polytopes of the restriction to $L$ and contraction of $L$,
omitting isolated vertices. This follows by taking any maximal
forest of $L$ and completing it. Hence the facet condition is
exactly that both factors have connected matroids. Unless the
contraction is a singleton loop, $L$ must be induced on its
vertices, since a missing internal edge becomes a loop.
The exceptional case is just deletion of a single edge leaving
a spanning block. This proves completeness of the recursion by
proper vertex subsets together with the deletion cases.

For each facet missing the earliest tree put
$h=r(L)-|S_0\cap L|>0$. The facet functional is primitive in
the total-sum lattice, as witnessed by a difference across
the two parts. The lattice along the facet is the product lattice.
Thus coning multiplies simplex determinant by $h$.
On the product, the first vertex is the pair of first vertices,
since the two ordered edge lists are merged. The same holds
on every product face. The pulled simplices therefore interleave
the two factor recursions. More explicitly a facet of the
product missing the first vertex takes a missing facet in one
factor and keeps the other whole. At each step the height is
the same as in the chosen factor. Induction gives
$$
   \binom{m-2}{|L|-1}
$$
interleavings for each pair of factor simplices. Each contributes
one simplex of determinant magnitude $h d_1 d_2$, with $d_1,d_2$
the factor determinant magnitudes. Summing these contributions
counts 43,625,311,979 simplices in this auxiliary triangulation.
Weighting by their determinants gives the volume above, hence
the size for the unit triangulation used in (1).

## 5. A deformation of the actual term (3)

For a check independent of the global choice of heights,
initialize the scalar for (3) on a second path ending at the
same undeformed denominator. Number the 1,248 cotree six-sets
in increasing lexicographic order starting with zero.
Take the fifteen columns indexed by
$$
       215,231,375,382,390,402,432,492,699,703,738,760,980,1036,1118.
$$
Use their ordered matrix $B$ with first coordinate one and the
first fourteen edge indicators below. The [integer checks](leading.json)
give $|\det B|=1$ and
$$
          B\mathbf 1/2=(15/2,1+\nu_0,\ldots,1+\nu_{13})^{\mathsf T}.
$$
Give these columns height zero, column 217 height one and
each other column $j$ height $(16!+2)^{1024+j}$. The subdivision
is simplicial since in a determinant test against an affine
basis every nonzero height enters at a different power with
coefficient of magnitude at most $15!$. At the indicated point
the zero-height simplex is strictly active. The coordinates
of column 217 in $B$ are $1$ at slots 0 and 9, $-1$ at slot
8 and zero elsewhere. All 1,248 columns have coordinates in
$[-12,12]$ in this basis.

Denote the scalar integral without its coefficient by $I(z)$
on this path. The gamma substitution of
[equation (7)](../../../circuit-general/rational-pole-closure/initial.md#3-why-the-gamma-products-initialize-the-physical-solution)
gives for $0<z<1$
$$
 \boxed{\displaystyle
 0\le
 \frac{2\arccos\sqrt z}{\pi\sqrt{1-z}}
    -\frac{I(z)}{128\pi^7/135135}
 \le 1232\cdot5^{15}z^{256}.}                                     \tag{4}
$$
Indeed the normalization is $\Gamma(1/2)^{15}/\Gamma(15/2)$.
After dividing by it, the expectation with just the extra
column 217 included is $\mathbb E e^{-z A B'/C}$ for independent
unit-rate gamma variables $A,B',C$ of shape $1/2$.
Averaging over $A$ gives $\sqrt{C/(C+zB')}$. The ratio
$B'/(B'+C)$ is beta of parameters $1/2,1/2$. Setting the
ratio equal to $u^2$ leaves
$$
             \frac2\pi\int_0^1\frac{du}{\sqrt{1-(1-z)u^2}},
$$
the first term in (4). Each other column has height at least
$12288$. Its cost in the expectation is bounded using
$1-e^{-x}\le x^{1/48}$ for $x\ge0$. Thus each of the fifteen
gamma moments uses an exponent in $[-1/4,1/4]$ and is at most
five by splitting the integral at one. Summing the losses
proves (4).

At $z=1/4$ the elementary factor is $4/(3\sqrt3)$.
The [receipt](leading.json) encloses $10^{130} I(1/4)$ strictly
between successive integers using the error in (4), alternating
arctangent bounds for $\pi$ and integer square roots.
The point $1/4$ is an initialization check. The physical point
is $z=1$, at which (1) uses the complete continued functions.

## Reproduction

In this directory with Python and python-flint run

~~~sh
python3 -B periods.py | cmp - periods.json
python3 -B cells.py | cmp - cells.json
python3 -B leading.py | cmp - leading.json
~~~

The first run reports progress per core on standard error.
All signed weights and the finite rows are taken from tracked
files. The large auxiliary subdivision is counted by 77,007
ordered graph subproblems. No files of size proportional to
the reported volume are needed for these checks.
