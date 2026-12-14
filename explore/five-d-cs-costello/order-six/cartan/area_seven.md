# Two-source flow volumes in the full seventh-order equation

Use the [seventh-order cubic normalization and detector](rank_seven.md)
with $t=171/250$. Keep the tree terms and the nonplanar trace computation
there. The following bounds use the actual accessible current volumes,
including a reciprocity test between the two current components.
$$
 \boxed{\begin{gathered}
 k_7(N)=-1/5040+d_2N^2+d_4N^4+d_6N^6,\\
 |d_2|\le43237,\qquad |d_4|\le4290,\\
 k_7^{(j)}(N)<0\quad (0\le j\le6,\ N\ge12940).
 \end{gathered}}
$$

## Directed volumes with two charges

Let $(o,a,b,s)$ be the positions of the four exterior slots in cyclic
matrix order. The horizontal current $x$ carries unit charge from $o$ to
$a$. The vertical current $y$ carries $t$ from $a$ and $1-t$ from $b$
to $s$. We also use $y'=y+t x$, with the charge $t$ moved to $o$.
This is a unit Jacobian shear in chord space.

Each current is oriented along its positive flow. The exceptional zero
edges lie in a finite union of chord hyperplanes, since every edge belongs
to a cycle. Electrical flows have no directed cycles by the strict drop
of potential along every oriented edge. We first enlarge the domain to
all positive flows on acyclic orientations, ignoring the lengths.
For $y$ each such orientation has sole sink $s$, with all sources among
$a,b$. A charged vertex with an incoming edge must have one outgoing
edge. Each other vertex apart from $s$ has one or two outgoing edges.

The [orientation count](area_seven.cpp) records two rows per permutation,
distinguished by the absence ($r=0$) or presence ($r=1$) of a directed
path $o\to a$. At loop number $h$ the corresponding volumes are
$$
 V_r(o,a,b,s;t)=
 \sum_{j=0}^h M_{r,j}(o,a,b,s)\frac{t^j(1-t)^{h-j}}{j!(h-j)!}.
$$
Here volume is in unit chord coordinates, and $M_{r,j}$ are nonnegative
integers. To see this, process vertices topologically. At each split,
choose the first outgoing flow freely between zero and the total supply
there. All other outgoing currents follow by conservation. There are
$h$ splits, and the chosen coordinates and the chord coordinates express
each other by integral affine maps in the free variables. The determinant
has absolute value one.

Integrate in reverse order in the divided powers $z^i/i!$ of flow $z$.
A split with outgoing exponents $u,v$ gives exponent $u+v+1$ of its
supply, with coefficient one by the beta integral. A merge with exponent
$k$ gives each pair of nonnegative exponents adding to $k$, again with
coefficient one. A charged through-vertex does the same for the arriving
flow and the added charge. A source assigns its whole exponent to its
charge. This proves the formula and the algorithm. For each fixed slot
assignment there are at most $2^{19}$ orientations with at most
$7^{14}$ recursion leaves each, so signed 64-bit counts suffice.
At $t=0$ the vertex $a$ is passive, as any split at a source has strictly
positive exponent. Thus the endpoint gives the ordinary one-source
volume from $b$ to $s$. The other endpoint exchanges the sources.

## Joint restriction from electrical reciprocity

Write $X,Y,Y'$ for the potentials, with current directed from high to
low potential. Symmetry of the inverse grounded Laplacian gives
$$
 \begin{aligned}
 Y_o-Y_a &= t(X_a-X_s)+(1-t)(X_b-X_s),\\
 Y'_o-Y'_a &= t(X_o-X_s)+(1-t)(X_b-X_s).
 \end{aligned}
$$
The extrema of $X$ are $X_o$ at the source and $X_a$ at the sink.
Partition the enlarged horizontal domain by paths. The volumes for
$s\to b$, $b\to s$, and neither are respectively
$$
 L=V_1(s,b,o,a;0),\quad
 R=V_1(b,s,o,a;0),\quad
 H=V_0(s,b,o,a;0)-R.
$$
In the first case $Y_o-Y_a<0$, excluding a path $o\to a$ in $y$.
In the second $Y'_o-Y'_a>0$, excluding a path $a\to o$ in $y'$.
Let $V_r=V_r(o,a,b,s;t)$ and $V'_r=V_r(a,o,b,s;t)$. At fixed $x$
the $y$ and $y'$ domains have the same volume by translation. With
$W=\min(V_0+V_1,V'_0+V'_1)$ the accessible joint volume is at most
$$
             L\min(W,V_0)+R\min(W,V'_0)+HW.
$$
The [exact assembly](area_seven.py) checks both one-source endpoints
and reversal symmetry and tests disjointness $H\ge0$ on every row.

## All graphs and ranks

In the [Gaussian count](../logarithmic/count.md) the geometric bound
for a given assignment can be multiplied by the displayed joint volume.
For each cyclic word replace its multiplicity four in
[the original sum](rank_seven.md#original-trace-weights) by the sum of
the four volume bounds with that word. Keep the graph automorphism
divisor, the area factors $(2-t)^{7-h}$ and the detector divisor unchanged.
The [receipt](area_seven.json) gives the six exact quadratic and quartic
sums over graphs, two at each loop number, before these area and detector
factors. The same execution recovers the original three rows on setting
each volume to one.

Adding the tree terms gives the stated bounds. With the
[leading coefficient](mesh_bounds.md) and $N=12940$ we have
$$
 10^{20}(1+43237N^2+4290N^4)-2562237312673289N^6
 =-847117027647342338532552312384000000.
$$
After division by $N^6$ the positive terms decrease and this upper
bound also covers $N^j(6-j)!\,k_7^{(j)}(N)/6!$ with the same scaling.
The threshold is sufficient and leaves the individual signs of $d_2,d_4$
open.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B area_seven.py | cmp - area_seven.json
~~~
