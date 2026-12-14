# Integer sources by simultaneous cycle minors

Here is an independent construction for the [universal source test](../../explore/circuit-general/source-support/universal.md).
It uses the cycle columns directly. All resistances are one.
The construction does not require guessing sources or a generic
sample and works in both ranges of the dimension relative to the
loop number.

## Packing after every omission

Take a connected graph with $n\ge1$ loops and $N=nH+1$ ordered
edges in holomorphic dimension $H\ge1$, and let $C$ have a
fundamental cycle basis in its rows. For an edge set $J$ write
$n_J$ for its cycle rank. If $S$ is the complement of $J$ then
$$
                 \operatorname{rank} C_S=n-n_J .
$$
Indeed the kernel on restricting the cycle space to $S$ consists
exactly of cycles supported on $J$. Thus the strict inequalities
$|J|>Hn_J$ on all nonempty proper subsets are equivalent to
$$
             |S|\le H\operatorname{rank} C_S
                  \quad\text{on every proper }S.
$$
Necessity also follows immediately from the
[volume rank argument](../../explore/circuit-general/source-support/README.md#why-a-small-support-forces-a-zero).

Fix any one omitted edge $h$. The remaining $nH$ columns can be
partitioned into $H$ bases by [Edmonds, Theorem 1](https://upload.wikimedia.org/wikipedia/commons/2/2d/Minimum_partition_of_a_matroid_into_independent_subsets_%28IA_jresv69Bn1-2p67%29.pdf).
Here is a direct verification of the algorithm used below.
Maintain disjoint independent classes while adding columns.
From the next unassigned column, search for a shortest sequence
of exchanges. A column outside a class can enter it immediately
if independent of that class. Otherwise draw arrows to precisely
the class members it could replace, equivalently the nonzero
coordinates in its unique expansion in that class.

If no class can accept any reached column immediately, the
reached set $S$ is spanned by its intersection with each class.
Those intersections are independent, so
$|S|=1+H\operatorname{rank} C_S$, impossible. On a shortest
successful route replace each displaced member by its predecessor
and add the last column to the accepting class. Within one class
the coordinates of the incoming columns on the replaced members
form a triangular matrix with nonzero diagonal, in route order.
A coordinate on a later replaced member would give a shortcut.
Thus the exchanges preserve the class span and independence,
and the accepting class can still take the extra column. This
proves the packing, as all classes must finish with size $n$.

## Making the bases simultaneous

To each edge assign an $H$-vector $g_e$ and make a matrix $W$
with columns consisting of the blocks $g_e^i C_e$ in component
order. Initially use a separate assignment for every omission,
with the coordinate vector of the class in its partition.
Every $W_{\widehat h}$ is then invertible. Its determinant is
a unit up to sign because every basis of the cycle columns
is complementary to a spanning tree.

Process the edges one at a time. When processing edge $e$,
the $N-1$ determinants that contain it impose nonzero linear
forms in $g_e$. Each form is nontrivial because the present
choice for that omission works. Set the first coordinate to
one. For each later coordinate, avoid the zeros of the forms
having that coordinate as their last nonzero coefficient.
There are at most $N-1$ forbidden values. The first $N$ integers
of the list $1,-1,2,-2,\ldots$ suffice. Use the new vector
in every omission containing the edge. Induction gives common
integer directions, all entries bounded in magnitude by
$\lceil N/2\rceil$.

With zero-based labels set
$$
 \delta_e=(-1)^e\det W_{\widehat e},\qquad Y_e=\delta_e g_e .
$$
The $\delta_e$ are all nonzero and $W\delta=0$. Consequently
$CY=0$. With $B$ the grounded edge-by-vertex incidence matrix,
take the columns of $B^{\mathsf T}Y$ as sources, balancing
at the omitted vertex. These are integers. The currents at unit
resistances are exactly $Y$ by the voltage and divergence
equations. Every signed maximal minor of the actual volume
matrix $\Psi$, with entries $C_{re}Y_e^i$ in row $(i,r)$, is
$$
              (-1)^h\det\Psi_{\widehat h}
                     =\prod_e\delta_e\ne0 .
$$
In particular every current component is nonzero on
**every edge**. With resistances fixed at one, the nonzero
volume is a polynomial nonvanishing condition in the sources.
This proves genericity on the balanced source space.

## From the density to integrated words

For any such nonzero density let $R$ be the dimension of the span
of $C_e C_e^{\mathsf T}$, and $r=\min(n,H)$. The word test of
[the earlier degree argument](2026-12-13-spatial-cores.md#a-smaller-determinant-insertion)
and the [four-loop census](../../explore/circuit-general/high-four/census/README.md#from-the-determinant-to-integrated-nonvanishing)
can be run with top row $w_e=C_e^{\mathsf T}C_e>0$, since the
strict inequalities exclude zero cycle columns. Namely
$$
  \det\begin{pmatrix}w\\ \Psi\end{pmatrix}
             =\left(\sum_e w_e t_e\right) U^H D .
$$
Here $t_e$ are arbitrary positive resistances, $U$ the cycle
determinant and $D$ the signed density. Inserting this determinant
makes the integral positive by continuity, strict convergence and
the [tree bounds for all words](../../explore/circuit-general/twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals).

Write the currents as a fixed routing plus $C^{\mathsf T}A$.
Every variable row of $\Psi$ and also $w$ are in the same
$R$-dimensional row space of the quadratic cycle entries.
Thus at most $R-1$ variable rows can be selected in a nonzero
multilinear term. Also the variable columns come from the map
$S\mapsto SA$ on symmetric $n$ by $n$ matrices, of rank at most
$nr-\binom r2$ by counting symmetric forms killing the column
space of $A$. The entries of $A$ are affine in the currents.
Consequently some actual original word of length at most
$$
                         \min(R-1,nr-\tbinom r2)
$$
has nonzero integral. All greater lengths occur by conservation
at a vertex with nonzero source. In fact, for any prescribed word
of length $j$, insert also its square in the positivity argument.
All its factors are nonzero at unit resistances. The same sources
therefore allow that prescribed word as part of a nonzero word at
every length from $2j+\min(R-1,nr-\tbinom r2)$ on, simultaneously
for all words. This uses the earlier four-loop argument on the
all-dimensional construction. This is an existence statement
and does not evaluate the period or imply a nonzero bare kernel.
The previous degree estimate already suffices on the six-loop
controls. Here the constructive step is obtaining the nonzero
density from the strict inequalities alone.

## Exact replay

The [implementation](2026-12-13-universal-frame.py) starts from
the same graphs and split locations as the
[six-loop census](2026-12-13-source-support-weight.json),
discarding all its sources, resistance settings and determinants.
It uses shortest exchange paths for every omission, and updates
the linear tests by the appropriate inverse matrix column in
transposed convention. It then solves independently for grounded
potentials, recovers all currents and compares every signed
physical minor to the product above.

| Checked graphs | Assignments | Signed minors | Largest direction entry in magnitude | Largest source in magnitude |
|---|---:|---:|---:|---:|
| Six-loop subdivisions | 119 | 2,003 | 4 | 101,328 |
| Tetrahedra, cycles and parallel edges | 25 | 246 | 2 | 73,924,608 |

Among the 119 assignments the bounds $9,10,11,12,13,14$
occur $2,8,52,24,19,14$ times respectively. In case zero
at $H=2$ the tree count is $490$ and every signed cofactor is
$-2860857936750927937536$. The additional cases use $H=2,\ldots,9$ on
tetrahedra with chain lengths $(2,1,1,H-1,H-1,H-1)$ in
lexicographic edge order, $H=1,\ldots,9$ on cycles of length
$H+1$, and two through nine loops on parallel edges at $H=1$.
Eight deliberately invalid graphs with three paths of lengths
$H+1,H-1,1$ return the first path as a blocked set of rank one.
The [receipt](2026-12-13-universal-frame.json) hashes every
positive control with its full source frame except the balancing
vertex and its complete list of directions and signed minors.

~~~sh
python3 -B 2026-12-13-universal-frame.py | cmp - 2026-12-13-universal-frame.json
~~~
