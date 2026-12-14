# One prescribed source and a signed plane determinant

Let $n\ge1$ be the number of loops, $H\ge2$ the holomorphic dimension,
and let the connected graph have $nH+1$ edges. Assume the
[strict inequalities](../../explore/circuit-general/source-support/README.md#why-a-small-support-forces-a-zero)
$|J|>H n_J$ for every nonempty proper edge set $J$, where $n_J$
is the number of independent cycles in $J$.

**Any nonzero balanced real charge may be prescribed as the first
source.** One can choose the other $H-1$ sources integral so that
the signed density is nonzero at some positive rational resistances.
For those same sources there is a nonzero integrated original current
word at every length from the
[degree bound](2026-12-13-spatial-cores.md#a-smaller-determinant-insertion)
onward. This follows by inserting the augmented current determinant
and expanding, then multiplying by incident current sums. It concerns
some choice of currents at each length and gives no sign for the bare
integral.

The plane case below is independent of the general argument. It
allows all pairwise distinct first potentials held fixed and gives
an explicit choice of grids. It also computes the orientation in
the [moving-terminal examples](2026-12-13-changing.md#independent-sign-of-the-infinite-family).

## Reaching an open set of first potentials

There are at least three vertices. There is no cut vertex, since
splitting there into nonempty edge sets gives additive cycle ranks
and hence at least $nH+2$ edges. Write $B$ for the edge-by-vertex
incidence matrix, with $+1$ at the tail and $-1$ at the head,
omitting a grounded vertex column. Let $c$ be the positive
conductances, $t_e=1/c_e$, and let $a$ be the prescribed first
charge with the grounded entry omitted. The first potentials are
$$
         x=L^{-1}a,\qquad L=B^{\mathsf T}\operatorname{diag}(c)B ,
$$
with value zero at the grounded vertex.

For any two distinct vertices $u,v$, order the vertices starting
with $u$ and ending with $v$ so each prefix and suffix is connected.
Start with a path between them. Each remaining component sees at
least two vertices already ordered. Join two such vertices through
that component and insert the new internal vertices in path order
between them. Every intermediate vertex still has both an earlier
and a later neighbor. Continuing gives the required order.

Since the full charge vector is nonzero, some proper prefix has
nonzero total charge. Use a tree on that prefix, a tree on the
complement, and one joining edge. With conductances off this tree
set to zero, $L$ is still invertible. The current through the
joining edge equals the prefix charge up to sign. The voltage
between $u,v$ is affine in that edge resistance with nonzero slope,
so it does not vanish identically. Thus for every pair $x_u-x_v$
has nonzero numerator as a rational function of $c$. The product
of the finitely many numerators is nonzero. Cramer's rule makes
each numerator affine in each $c_e$ separately, because the
corresponding change has rank at most one even after replacing a
column by $a$. Consequently conductances in
$\{1,\ldots,1+\binom{|V|}{2}\}$ suffice to make all potentials
distinct by iterated interpolation.

At such a point,
$$
      d x=-L^{-1} B^{\mathsf T}\operatorname{diag}(Bx)\,d c
$$
has full grounded rank. The attainable first potentials therefore
contain an open set. All other potential columns can be varied
freely at each fixed $c$ by choosing their charges.

By the [unrestricted construction](../../explore/circuit-general/source-support/universal.md)
the maximal cycle minor formed from edge differences is a nonzero
polynomial in the potential coordinates. To apply it here multiply
each current column of the volume matrix by $t_e$, which replaces
that edge current by its potential difference. This preserves
nonvanishing. A nonzero polynomial cannot vanish on the open set
just constructed. We may perturb the conductances to positive
rationals, then choose integral charges in the remaining columns
by interpolation. In fact each free charge coordinate has degree
at most $n$ because it affects just $n$ rows of the minor at
fixed conductances. The grid $\{0,\ldots,n\}$ suffices for each
ungrounded charge, restoring balance at the grounded site.
The finite conductance grid above certifies distinctness alone
in general dimension.

## A signed identity for two holomorphic dimensions

Now $H=2$, $|V|=n+2$ and there are $2n+1$ edges. Number the
grounded vertex zero and orient the first edge $0\to1$.
Write $x,y$ for the two grounded potentials, $u=Bx$, $v=By$,
and $B_*$ for $B$ with column 1 removed. Define the square
anchored rigidity matrix
$$
       R=[\operatorname{diag}(u)B\mid
              \operatorname{diag}(v)B_*].
$$
It differentiates half the squared edge lengths with both velocities
at vertex zero and the ordinate velocity at vertex one suppressed.
With a primitive integral cycle basis $C$ and $U=\det(C
\operatorname{diag}(t) C^{\mathsf T})$, the component-first
signed density $D$ satisfies
$$
       \boxed{u_0\, U^2\Big(\prod_e t_e\Big)D
               =(-1)^{n+1}\det R .}                              \tag{1}
$$

For a proof put $\Delta$ equal to the determinant of the columns
$(u_e C_e,v_e C_e)^{\mathsf T}$, written as two vertical blocks,
omitting edge zero. Then $\Delta=U^2(\prod_e t_e)D$.
For an ordered partition $(I,J)$ of the remaining edges into
two increasing lists of size $n$, write $\epsilon$ for the sign
of the shuffle $(0,I,J)$. Expansion of $\Delta$ contributes
$\epsilon u_I v_J\det C_I\det C_J$, with subscript products for
the edge variables. The complementary maximal minors of $C$
and $B$ agree up to the permutation sign and one fixed sign.
Indeed their spaces are orthogonal complements and evaluation
on a tree and its complement fixes the factor to a unit.
The permutations $(I,0,J)$ and $(J,0,I)$ differ by sign
$(-1)^{n^2+2n}=(-1)^n$. Thus
$$
          \det C_I\det C_J=(-1)^n\det B_{0J}\det B_{0I}.
$$
Here $B$ is restricted to the listed rows. In $R$ the first
edge must occur in the first block, since its $B_*$ row vanishes.
The second block contributes $\det (B_*)_J=-\det B_{0J}$.
This proves (1) term by term.

## Holding all abscissae fixed

The usual graph condition for plane rigidity is
[Laman's count](https://doi.org/10.1007/BF01534980). For the
connection with parallel drawings see
[Whiteley, Theorem 60.2.4](https://personal.utdallas.edu/~besp/rigid/Whiteley_Chapter.pdf#page=22).
Here we prove directly what is needed with one coordinate prescribed.

The strict inequalities say that every set of $s\ge2$ vertices
spans at most $2s-3$ edges, with equality on the whole graph.
Indeed each connected edge set has cycle count equal to edges
minus vertices plus one, and one may sum the bounds over
nontrivial components. In particular the graph is simple.
For **any pairwise distinct real abscissae** we can choose ordinates
so the only velocities preserving all squared edge lengths to
first order are translations and rotation.

Induct from a single edge. Beyond that case the count forces
minimum degree at least two and some vertex of degree at most
three. At a vertex of degree two remove it, apply induction,
then choose its ordinate off the line through its two neighbors.
After subtracting the old rigid motion the two independent bars
force zero velocity at the new site.

At a vertex of degree three remove it and join a pair of its
neighbors so the count is restored. Such a pair exists. Otherwise
each pair lies in a tight set of remaining vertices, meaning one
with the maximum $2s-3$ edges, including the possibility of a
single edge. No tight set contains all three neighbors since
restoring the vertex would violate the bound. Two tight sets
intersecting in two or more vertices have tight union by adding
their counts and subtracting the intersection bound. Thus the
three blocking sets intersect pairwise in exactly one vertex
and have empty triple intersection. Their edge sets are disjoint,
so their union has at least $2s-3$ edges on its $s$ vertices.
This again gives an impossible tight set.

Apply induction on the graph with the added edge. Choose the
three old neighbors noncollinear, which is possible by a small
ordinate perturbation preserving full rank. Place the new vertex
on the line of the added edge at its prescribed abscissa. Both
new bars along this line are nonzero and their equations imply
the old edge equation. Subtract a rigid motion on the old graph.
The noncollinear third bar and one of the first two bars then
force zero velocity at the new vertex.

With $u_0\ne0$ the three anchors remove exactly the rigid motions.
Thus $\det R$ is a nonzero polynomial in the ordinates. We may
fix both $y_0=y_1=0$ by subtracting an affine function of $x$.
In the matrix this just adds multiples of first-block columns
to second-block columns. Each nonzero term of the complementary
expansion uses a spanning tree in the first block. At least
one edge incident to each vertex therefore contributes no
ordinate factor. The degree in $y_i$ is at most $\deg(i)-1$,
so the grid
$$
                y_i\in\{0,\ldots,\deg(i)-1\},\qquad i\ge2,
$$
always suffices. Together with the finite conductance grid this
gives an integral second charge $Ly$ and proves the plane
statement without the general genericity argument.

## Exact census

The [calculation](2026-12-13-plane-rigidity.py) generates both
induction moves forward, keeping one representative per graph
isomorphism class and checking every induced vertex subset.
For each graph it prescribes a unit dipole on each individual
edge in turn, then a charge equal to the vertex label off ground
and balanced at zero. The [receipt](2026-12-13-plane-rigidity.json)
records hashes of all 9,516 charts and a complete example per
loop number. Every chart checks both current equations, the rank
of the conductance derivative, the cycle and grounded expressions
for $U$, and the nonzero signed identity (1).

| Loops | Graphs | Prescribed first charges | Unit conductances already gave distinct abscissae |
|---:|---:|---:|---:|
| 1 | 1 | 4 | 4 |
| 2 | 1 | 6 | 5 |
| 3 | 3 | 24 | 14 |
| 4 | 13 | 130 | 67 |
| 5 | 70 | 840 | 521 |
| 6 | 608 | 8,512 | 5,628 |

~~~sh
python3 -B 2026-12-13-plane-rigidity.py | cmp - 2026-12-13-plane-rigidity.json
~~~
