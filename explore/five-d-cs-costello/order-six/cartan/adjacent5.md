# Five integrated lengths on each of the four five-loop cores

Use [the split into 1,143 and 149 terms](fold.md). On the 149
marked triangles there is a choice of five lengths that keeps
**every** marked square root constant during the integration.
The ten scalar integrals now all have six-dimensional formulas,
with genus at most five per word. Combined with
[adjacent vertices](adjacent.md) and [triangles](five_lengths.md)
on the six-loop cores, the three Cartan equations use 33 scalar
integrals in dimension nine and ten in dimension six.

Keep the same finite column, shifts and normalization as in the
[split formula](fold.md). This is a change of variables in those
equations. It does not evaluate the remaining periods.

## The length choices

Number vertices and edges from zero in the order of
[the four representatives](fractions5.json). For each term use
the [isomorphism rule](fold.md#five-loops-with-a-distinguished-square-root)
without any special case, sending its distinguished edge outside
the following five.

| Core | Terms | Integrated edges | Rank before length integration |
|---:|---:|---|---:|
| 0 | 29 | 0, 1, 2, 3, 11 | 2 |
| 1 | 17 | 0, 1, 2, 7, 10 | 3 |
| 2 | 45 | 0, 1, 2, 7, 11 | 2 |
| 3 | 58 | 4, 3, 5, 11, 1 | 3 |

Core three retains its [triangle calculation](five_lengths.md).
On each other core take vertices 0 and 5 in that order.
The first three lengths meet vertex 0, the fourth and fifth
are the two other edges of vertex 5. Call these last two $x,y$.
Fix one length outside all five at one.

After the position integration the scalar on every term is
$\pi\sqrt{T_d}\,P/U^{15/2}$ in the notation of
[the marked calculation](fold.md#five-loops-with-a-distinguished-square-root).
There is no residual dependence on position fractions. In particular
$P$ is polynomial also in $x,y$, and $\sqrt{T_d}$ is independent of
both. The three incident degrees and total permit the
[259-point rule](poles.md#the-shortened-rule). Equivalently multiply
$P$ by $U^6$ and use the original $27/2$ denominator. This latter
description gives exactly the pole lists used in
[the adjacent calculation](adjacent.md#isolating-just-three-moving-moments),
including the restriction to $A,B_i$ on the angle coefficient.
All four cores are connected after any two vertex deletions.
The eight pencils in $x$ on each of cores zero through two have
positive intercepts and slopes, and generically distinct roots.
Indeed the tree and separating forest descriptions give nonnegative
coefficients, and the [receipt](adjacent5.json) supplies nonzero
specializations in every case. A triangle elsewhere on core zero
does not enter these conditions.

Thus use the same [transport formula](adjacent.md#differentiating-while-fixing-the-two-roots)
in $y$, its square-root choices and its endpoint convention.
Absolute integrability follows for every term before the five
length integrations by the contraction and position calculations.
In particular the choice of separate isomorphisms on the same
domain does not impose a new joint cutoff.

## The two unshared terminals

There is a stronger bound for six of the nine transports on each
adjacent pair. This also applies to the six-loop
[adjacent choices](adjacent.md#affine-data) with the terminal shared
by $x,y$ numbered first, as it is here. Terminal numbers in this
paragraph start at one and refer to the neighbours of the deleted
vertex.

In the residual graph, omission of both $x,y$ isolates terminal
one. Therefore neither $A$ nor $B_2,B_3$ has an $xy$ coefficient.
For $A$ the tree must be connected. For $B_i$ a spanning two-forest
must put both other terminals together, impossible for $i=2,3$
if terminal one is isolated. In fact the $xy$ coefficient of
$B_1$ equals either single-edge coefficient of $A$ since all three
count the trees of the graph without terminal one.

Write $A=A_0+A_1 x$ and $B_i=B_{i0}+B_{i1}x$. In the notation of
[the genus calculation](adjacent.md#the-alphabet-and-the-genus-bound),
the first moving root satisfies
$$
       p^2=A_0-A_1 B_{i0}/B_{i1}.
$$
For $i=2,3$ this is affine in $y$, since both slopes in $x$ are
constant. The boundary root $w^2=A_0$ and $z^2=C_0$ are affine too.
For either interior fraction $q^2$ equals an affine polynomial up
to rational squares over the complex constants by the resistance
variation identity there. Thus a field for each such word has at
most three finite branch values and possibly infinity. Every
ramification index is two, so the genus is at most one. The three
transports for $i=1$ keep genus at most five. Each direct rational
remainder uses just $q,z$, with at most four finite branch values
and possibly infinity, giving genus at most two.

## Checks

The [replay](adjacent5.py) reassigns all 91 terms on cores zero,
one and two, then repeats the signed rational tests of
[the split formula](fold.md#replay-and-rank-scope). Its ranks are
for the new sums on twelve lengths, before the five integrations.
Core three is unchanged. The script enumerates the cotrees, checks
all 84 pairs of roots and the nine resistance variation square
classes, and lists the genera of the word fields at the test
lengths. The genus bounds above are uniform on the regular locus.

~~~sh
python3 -B fold.py /tmp/star.jsonl --rows /tmp/fold.jsonl | cmp - fold.json
python3 -B adjacent5.py /tmp/fold.jsonl | cmp - adjacent5.json
~~~
