# First currents on the six incident triangle subdivisions

The [nonincident placements](v7_triangles.md) complete the nine
graphs with a single subdivision on one triangle and a double
and a single on the other. All nine admit the same four rational
readings.

In the [historical bulk3 list](../fiveloop/enum_d3.json) suppress
the four bivalent sources and consider the cubic core V8_1. It has
two disjoint triangles and a unique edge joining them. Put one
source inside a side meeting this join. Put the other three inside
the opposite triangle, two on one side and one on another.
[Enumeration](z5_triangles.py) among all 136 V8_1 records gives
exactly the following six graphs. The “incident” column describes
the **twice** subdivided side. Positions use the original labels.

| Graph | Incident | Positive first entries out of 48 | Ratio of the last two coefficients | Real mixtures needed |
|---|---|---:|---:|---:|
| [69](current_69.json) | no | 19 | $-572/12495$ | 4 |
| [70](current_70.json) | yes | 22 | $3482/53655$ | 5 |
| [71](current_71.json) | no | 16 | $52/20727$ | 4 |
| [73](current_73.json) | yes | 31 | $-12832/2114595$ | 5 |
| [74](current_74.json) | yes | 30 | $-4/27685$ | 5 |
| [75](current_75.json) | yes | 32 | $-36/121765$ | 5 |

We use the formal coefficient order $1,\zeta(3),\zeta(5),\zeta(7),
\zeta(3)^2$. No independence of real periods is assumed. Each ratio
multiplies the fourth coefficient to give the fifth. All first entries
outside the positive count are strictly negative. Graphs 73 and 75
are the [previously evaluated members](z5_mixed.md). The other four
use 56 new [two-star integrations](z5_first.py). Each computes 14
slots after incidence and the last dipole identity. That identity gives
$8F_{47}=3K$ on 69 and 71, and $8(F_{46}-F_{47})=3K$ on 70 and 74,
where $K$ is the bare value and $F_{3e+j}$ uses edge $e$ and the
$j$th balanced basis charge, starting at zero. Each scalar transfer
retains every perimeter factor. All diagonal remainders vanish.

## A geometric sign test

Use any nonzero charge $(a,b,c,-a-b-c)$. The directional rank
including the bare value is four off $a=0$ and three on it. The
bare value itself is available by conservation using all edges.
Two different graphs together give rank five off this plane
because all six ratios differ. The same lower bounds apply at
every positive length by inserting constants at the unused slots.

Indeed, remove the bare line and take primitive rows as in the
[binary multiplication proof](z5_mixed.md#a-binary-multiplication-law-at-73-and-75).
The basis is $0,1,3,7,10$ for all six. The high column is supported
exactly on edges 10 through 15, where it is a nonzero multiple of
$a$. The [receipt](z5_triangles.json) includes the invertible
four-by-four matrix $L$ converting the four low rows to coefficients
of $q(u,v)(s u+t v)$. Here $(s,t)$ acts on the two low columns
and $q=q_0 u^2+q_1 uv+q_2 v^2$ runs over binary quadratics by
an invertible linear change of $(a,b,c)$. This proves the ranks.
Write $f_0q_0+f_1q_1+f_2q_2$ for $a$ up to scale. Direct computation
gives
$$
 f_0 f_2-f_1^2>0
 \quad\Longleftrightarrow\quad
 \text{the twice subdivided side meets the join}.
$$
It is strictly negative in the other two cases. This sign is
independent of rescaling $f$ by any nonzero real number.

For arbitrary constant mixtures of first rows, with the bare
value supplied, the [cofactor argument](z5_mixed.md#minimum-fixed-linear-readings-on-either-graph)
applies without a sign assumption through its final discriminant
test. Three readings always fail. In the positive case five
are necessary and sufficient over the reals, and four over the
rationals or complex numbers. In the negative case four suffice
over **every** characteristic-zero field. Indeed if $f_0=0$ the
plane $f=0$ contains a square. Otherwise, with $d=f_0f_2-f_1^2$,
failure of four would force every nontrivial $x^2+d y^2$ to be a
nonzero square. Then $d$ is a square and every sum of two squares
is a square. In particular the positive rational $-d$ is a square
by repeated addition and division. Thus $-1$ is a square,
contradicting nonvanishing. This gives the stated threshold for
mixtures on each graph individually.

## Actual edges and constant insertion

The answer for a fixed set of original edge readings is different.
Require each graph on its own to keep its complete first rank in
every nonzero direction, with its bare vector supplied. The same
set of labels must work on all six. For the last two rows of the
table also require the readings to supply each of the three
constant source coordinates by conservation. These permit the
same support at every word length as above.

| Field | Constant insertion required | Minimum | Number of minimum sets | One set |
|---|---|---:|---:|---|
| rational | no | 4 | 712 | 0,1,3,10 |
| real or algebraically closed | no | 5 | 752 | 0,1,3,7,10 |
| rational | yes | 7 | 161 | 0,3,6,11,13,14,15 |
| real or algebraically closed | yes | 8 | 652 | 0,1,3,5,7,10,13,15 |

Let $r$ be the dimension of the selected rows after removing $K$
and writing each as a single vector of coefficients in all charge
coordinates. At $r=5$ they keep the whole response. At $r<4$
they fail by the three-reading argument. At $r=4$ some selected
edge must be at least 10 to see the high column.

Suppose such a high edge occurs. For any basis of four selected
rows, write them in the five-row basis above. Take the kernel
vector $z$ of this four-by-five matrix. After retaining one high
row the other three low readings have a one-dimensional kernel
on cubic coefficients, generated by the binary cubic with vector
$h=L(z_0,z_1,z_2,z_3)^{\mathsf T}$. Indeed removing the last
component of $z$ drops precisely the high row from the constraints
after elimination. Over the 1,820 four-sets, each graph gives 14
distinct projective cubics. All are irreducible over the rationals.
For each primitive cubic the receipt gives a prime preserving degree
and admitting no root. Thus no rational direction loses rank, also
over any finite extension of degree prime to three.

Every cubic has a real factor. For these irreducible cubics the
associated quadratic cofactor cannot lie in $f=0$. If it did,
the three Galois conjugate cofactors would all lie on this plane,
whereas they are independent by evaluation at the three distinct
roots. Thus a real direction off the plane loses rank. This proves
the five-edge lower bound even on 69 and 71 separately, in contrast
with their four arbitrary real mixtures.

Finally the flattened rows before primitive scaling satisfy
incidence and have rank five, so all their linear relations are
cuts. For $k$ selected edges let $c$ count the connected components
after deleting them, including isolated vertices. Cuts supported
there come from potentials constant on each remaining component.
Their dimension is $c-1$, so $r=k+1-c$. They give all constant
charge coordinates exactly if the four sources lie in separate
components. This requires $k\ge r+3$. The enumeration applies
these tests to every subset at the four candidate sizes. The
receipt includes the counts for each individual graph as well.

## Exact replay

~~~sh
for graph in 69 70 71 74
do
    python3 -B z5_first.py "$graph" --archive "$archive/$graph" | cmp - "current_$graph.json"
done
python3 -B z5_mixed.py | cmp - z5_mixed.json
python3 -B z5_triangles.py | cmp - z5_triangles.json
~~~
