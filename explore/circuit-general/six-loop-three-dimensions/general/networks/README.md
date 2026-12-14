# Replacing a designated chain by any series–parallel network

Take any of the [54 six-loop subdivisions](../README.md) of the complete
graph on five vertices in three complex directions. Choose **any** of
its ten chains, of length $L$. Replace that chain by a directed
two-terminal series–parallel network with $r$ independent cycles and
$3r+L$ edges. Require the resulting graph to satisfy the usual strict
inequalities on proper edge sets. Fix any finite word, prescribing
**each edge in the network and each component**, with repetitions allowed.
This includes the empty word.

**Theorem.** On each such graph, for this particular word, the span of
the integrated kernels over balanced rational sources is exactly
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
One may require every triple of distinct vertex sources to be linearly
independent. The kernel is purely holomorphic at zero displacement. We
use equality of rational spans, without assuming independence of the
three real numbers. The [scalar upper bound](../../../six-loop-source-polynomials/dipole.md)
applies also to words outside this network. The lower bound here allows
arbitrary mixtures of edges **inside** the one substituted network.

In particular at six loops one can prescribe marks on different segments
of any single chain. At seven loops the two parallel branches may
themselves be chains of lengths two and two. At higher loop order
parallel and series nodes can alternate arbitrarily.

The [simultaneous theorem](simultaneous.md) allows all ten networks
at once. It gives full span for arbitrary prescribed marked edges
when components vary, and includes fixed component lists under
disjointness and series-split conditions.

## Effective lengths

For a node of a binary series–parallel expression write $d$ for the
number of edges minus $H$ times the cycle rank, with $H$ the holomorphic
dimension. A leaf has $d=1$. If the children have lengths $a,b$, the
length of a series node is $a+b$, and that of a parallel node is
$a+b-H$. We use $H=3$ in the theorem. The local argument works for
$H\ge2$.

Every node satisfies $1\le d\le H$. The lower bound is the strict
inequality for its own edges. Removing a node removes its internal
vertices and reduces the cycle rank by its internal rank plus one,
since the rest of the graph connects the two terminals. This alternate
connection holds at the root and passes to either child. Applying the
strict inequality to the remaining edges gives the upper bound.
Conversely, if all these bounds hold, replacing a simple chain as above
preserves admissibility. To see this, take any subset in a node. Its
edge count minus $H$ times its cycle rank is positive for a nonempty
subset, and at least $d$ if it joins the terminals.
This follows by induction.
In series both children must connect. In parallel, two connecting
children add one cycle and a single connecting child has length at least
$d$ because the other child has length at most $H$. In the latter case
equality can also occur when that other length is $H$ and its subset
is empty.

For precision, in applying this argument to a proper subset of the
full graph it suffices to use **the weak bound** $\ge d$ in the
connecting case, including the equality just described. Use the full
original chain when the selected network edges connect, and no chain
otherwise. The full graph itself has excess one, which also suffices
for the comparison. A subset contained in the network was handled
above. Thus the criterion is exact.

## A coefficient of the source polynomial

Orient all chains and all constituent paths from input to output.
Reversal of any original orientation changes only fixed signs. In the
first component inject one unit at the input of the marked chain and
withdraw it at the output. Take arbitrary balanced sources on the five
old vertices in the other components. At each series junction $s$ put
a separate source $h_s v_s$, where $h_s$ is a scalar and the vector
$v_s$ has zero first entry. Do this also on the nine unchanged chains,
viewed as series expressions, and restore balance at a fixed old vertex.
Take the coefficient of $\prod_s h_s$ in the kernel with all marked
components first. Every internal vertex occurs once.

To choose the vectors in the replacement, give the root a set of
$L-1$ distinct basis vectors of the last $H-1$ directions, in a
determinant-one basis. Recursively assign a set of size $d-1$ to each node.

* In series split the set into disjoint sets of sizes $a-1,b-1$ and
  one vector $v_s$ at the junction.
* In parallel use child sets whose intersection is the parent set and
  whose union is the full basis. Their sizes are $a-1,b-1$.

The sizes guarantee these choices. For the original chain use the
root set in any fixed order at its $L-1$ internal vertices. On the
other chains keep the same junction vectors in both calculations.

Write $n$ for the original loop number, $m$ for the word length, and
$r_A,m_A$ for the number of loops and marks below a child $A$. For
positive integers let $B(i,j)=(i-1)!(j-1)!/(i+j-1)!$ and
$(i)_k=\prod_{u=0}^{k-1}(i+u)$. The indicated coefficient equals
the corresponding **bare** coefficient on the original graph times
a fixed orientation sign and the following strictly positive factor,
where $A,B'$ denote the left and right children.
$$
\begin{aligned}
 &(L-1)!\,\frac{(H-L+1)_{r+m}}{(H+n)_{r+m}}
 \prod_{\rm series} B(a,b)\\
 &\hspace{6mm}{}\times\prod_{\rm parallel}
 B\big(H-a+1+r_A+m_A,\ H-b+1+r_{B'}+m_{B'}\big).
 \tag{1}
\end{aligned}
$$
Both products are inside the replacement. The sign comes from
ordering the current and resistance coordinates and the basis sets.
It is independent of the external resistance values and sources.
One may consistently order the three parent witnesses using the
same basis slots at every node. Even separate signs on the three
rows preserve the rank test.

### Local coordinates and extraction

Use the [oriented current volume](../../../bulk3-angular/README.md#current-and-orientation-conventions).
Fix an exterior resistance and keep the equivalent resistance at
the root. Use the left resistance fraction $\tau$ at a series node
and the left conductance fraction $\rho$ at a parallel node.
All these variables range independently over the open unit interval
by recursive inversion.

At a node let $I$ denote its incoming current, $S$ its total internal
source and $U$ its voltage drop divided by equivalent resistance minus
$I$. At a leaf $U=0$. In series with junction source $J$ one has
$$
 U=\tau U_A+(1-\tau)(U_{B'}+S_A+J).
$$
In parallel one has
$$
 U=U_A+U_{B'},\qquad I_A=\rho(I+U)-U_A,\qquad I_{B'}=I-I_A.
$$
In particular every $U$ has zero first component and depends only on
internal ratios and sources. Use exterior chord currents including the
root incoming current, and one left incoming current for each parallel
node. These are unimodular coordinates on the flow space. For zero
sources the exterior integer circulations lift by routing through one
branch, and splitting an integer input by a freely chosen integer left
input gives all integer currents uniquely. Adding fixed sources merely
translates this argument.

At each parallel node subtract $\rho\,dI$ from $dI_A$, an operation
with determinant one since $dI$ comes from earlier currents. This gives
$$
 (I+U)d\rho-(1-\rho)dU_A+\rho dU_{B'} .
$$
The first coordinate is exactly $I^1d\rho$. Take all these rows first.
Henceforth set $d\rho=0$ in the other rows. Each such factor $I^1$,
and each mark, gives the first current of the root multiplied by the
parallel branch fractions on its path from the root.

Every column for a series variable $\tau_s$ is linear in the junction
source at $s$ and sources strictly below $s$. In its own $U$ its
coefficient is $U_A-U_{B'}-S_A-J$. Higher nodes transport this column
linearly. This applies also to the exterior currents because at fixed
equivalent resistances they depend linearly on the effective shifts.
There are exactly as many of these columns as junctions. For the
square-free coefficient each must therefore use its **own** source,
starting at the deepest junctions. Set all junction sources to zero
in every remaining column. In particular the total junction degree is at least the number of
series columns. Other monomials of that degree can repeat variables. Coefficient extraction commutes with
integration by finite polynomial interpolation and absolute convergence
at fixed sources.

### The local determinant

After this extraction a subtree of effective length $d$ leaves
$d-1$ free differentials of its shift $U$ in the assigned directions.
More explicitly, wedge its internal parallel rows in the last $H-1$
components with these $d-1$ shift rows. The coefficient on the series
variables in the subtree is, up to sign, the product of the following
local factors. Choosing other shift directions gives zero.

* In series the two sets are disjoint and the new column is $-v_s$.
  The factor is $\tau^{a-1}(1-\tau)^{b-1}$.
* In parallel a direction present only on the left contributes
  $-(1-\rho)$, and one present only on the right contributes $\rho$.
  A common direction contributes the two rows
  $(-(1-\rho),\rho)$ and $(1,1)$ with determinant $-1$. Thus the
  unsigned factor is $\rho^{H-a}(1-\rho)^{H-b}$.

This is an induction from the empty leaf determinant, expanding the
remaining rows in child shift rows. A constant change from the chosen
basis to standard coordinates contributes its determinant once per
parallel node in the transverse rows. **Use a basis of determinant
one** for (1). If a general basis is used, multiply (1) by the $r$th
power of its determinant, keeping the same orientation convention.
For $H=3,L=3$ the two specified parent vectors may require this
factor. Equivalently one can normalize one parent vector by its
nonzero determinant before comparing the two graphs.

The exterior rows now see exactly the same free shift directions as
for the original chain, whose integrated factor is $1/(L-1)!$ by
successive beta integration. Every internal parallel node in the left
subtree contributes one extra power of $\rho$, as does each left
mark. The right powers are obtained with $1-\rho$. These integrations
give the products in (1).

Finally the original chain's first current has moments
$(H-L+1)_j/(H+n)_j$ times the bare coefficient. Indeed in the
[chain formula](../../../bulk3-angular/chain_omissions.md#proof-by-coordinates-on-the-current-volume)
put unit routed flow on **every** segment. The first current is the
whole-chain tree probability $w_0$. Its signed density at fixed
exterior has weight $w_0^{H-L}(1-w_0)^{n-1}$ on the simplex of the
$L$ omission probabilities. Integrating the relative omissions adds
$(1-w_0)^{L-1}$. The stated moments follow without dividing by the
bare value. This proves (1).

## The 437 marked subdivisions

For a chain of any length we still need three independent parent rows
with the **same terminal dipole** in the first direction. Put that
chain in slot zero, from vertex 0 to vertex 1. The 4,680 labelled
length vectors have 437 orbits under permutations preserving the
unordered pair. The counts for lengths one, two and three are
151, 175 and 111. The original [fixed edge test](../dipole.json)
covers 54 of these orbits.

Take the three integer arrays in [the calculation](marked.json).
Use rows 0 through 3 at the first four old vertices and restore
balance at vertex 4. Divide each row at vertices 5 through 13 by
$p=1000003$ to obtain the junction vectors in chain order. The
division is exact. All transverse vectors are nonzero and every pair
is independent. In the parent bare kernel take the coefficient with
one power of every junction parameter, as above. Equivalently divide
the value on the displayed integer array by $p^9$ and reduce its
rational channel entries modulo $p$. The [fixed columns](../README.md#finite-source-formula-including-arbitrary-original-current-words)
supply one copy of each parameter. Thus for this coefficient the
potential columns use only the old sources, and all fraction integrations
are constant. The fixed-column permutation sign still counts
$c$ preceding averages for each junction in chain $c$, since
the average in slot zero is deleted, also when that slot is subdivided.

### Two fixed conductances

In the [reciprocal polynomial](../README.md#finite-source-formula-including-arbitrary-original-current-words)
the exponent in the distinguished conductance $g_0$ is zero.
In fact the [routed chain identity](../../../bulk3-angular/chain_omissions.md#proof-by-coordinates-on-the-current-volume)
with all routed amounts equal to one makes the original numerator
proportional to the total chain resistance to power five. Multiplication
by $g_0^5$ therefore removes this dependence. Equivalently a change
of $g_0$ acts by the same linear transformation on every potential
column, fixing all transverse junction vectors. Its determinant to
power six cancels the change of the sixth Laplacian determinant power.

Set $g_0=g_1=1$ and restore the exponent of $g_1$ by homogeneity of
degree fifteen. The eight remaining degrees lie in the slice with
first digit zero of the [previous lower set](../rank.py). Indeed one
can decrease the exponent of $g_1$ to zero without violating any
upper bound on the other nine exponents. This gives 223,724 nodes.
Checking all the original graphic cuts after restoring the degree
leaves 158,584 candidate terms. The same interpolation factorials,
Laplacian bounds and [level-nine scalar table](../../../k5/tables/K5_q9.json)
apply. Only the exponents and rational coefficients are reduced
modulo the prime. The three real period generators are kept formal.

[All 437 determinants](marked.json) are nonzero modulo $p$.
For example with lengths $(3,1,2,2,2,1,2,2,2,2)$ the three rows
in order $1,\zeta(3),\zeta(5)$ give
$$
 \begin{pmatrix}
184298&706428&638524\\
832329&648330&331737\\
366384&451292&742323
 \end{pmatrix},\qquad \det=343527\pmod{1000003}.
$$
This proves nonsingularity over the rationals. By (1) the three
parent coefficient values multiplied by nonzero rational numbers
are coefficient values on the prescribed larger graph. Each is a
rational linear combination of actual integrated kernels, by
polynomial interpolation. This proves the lower span for first
components.

### The prescribed components

For an actual balanced rational assignment $D$ from this interpolation
take a balanced rational assignment $G$ with all triples independent.
Such assignments exist. Each triple determinant is a nonzero polynomial
on the balanced space, since a fourth vertex can absorb its sum.
Their product is nonzero, and rational points are Zariski dense.
Apply the following matrix to the column at each vertex of $D+tG$.
$$
 \begin{pmatrix}
 1&0&0\\1&t&0\\1&0&t
 \end{pmatrix}.
$$
For $t\ne0$ divide the prescribed marked value by $t^{2(n+r)}$.
The source volume acquires exactly the removed factor by covariance.
Each marked component becomes a polynomial evaluating to the first
component of the corresponding $D$ current at zero. Thus interpolation
at $3(n+r)+2m+1$ distinct nonzero rational values avoiding the finitely
many triple roots recovers the first-component value. This proves the
theorem, including the general-position condition.

## Common integral witnesses

The [complete independent replay](../../../../../notes/reviews/2026-12-13-networks-full.md)
checks all 437 polynomial matrices. It also gives one common triple
of general-position integer assignments at each fixed added loop
number and finite insertion bound. For example, one triple with
free entries in the range 1 through 1,006,590 works for all 7,867
ordered expressions at seven loops through first order.

## Exact examples and replay

A binary tree with an ordered pair at every internal node needs no
operation labels. If $a+b\le H$ the node is series, otherwise parallel.
Conversely the rule gives an admissible replacement for every such
tree, of length $1+((E-1)\bmod H)$ on $E$ leaves. Indeed the length
test holds inductively. Thus for each parent length $L$ and each
$r\ge0$ there are
$\binom{2E-2}{E-1}/E$ ordered expressions, $E=Hr+L$, by splitting
the leaves at the root and using the Catalan recursion. These count
expressions, with different expressions allowed to define the same
graph.

For $H=3$, put two two-edge chains in parallel. In this example
$n=6,L=1,r=1$. The absolute ratios for no marks, one mark on every
edge and multiplicities $(0,2,3,0)$ respectively are
$$
 \frac1{18},\qquad \frac1{8580},\qquad \frac1{30030}.
$$
The [ratio evaluator](factors.py) takes the mark multiplicities as
leaves. Its [receipt](factors.json) also includes nested examples and
20,754 expression tests through ten edges at $H=2,3,4$.

Run here with the [parent dependencies](../README.md#reproduction).
The marked calculation accepts optional zero-based indices from
0 to 436 to restrict its output.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B marked.py | cmp - marked.json
python3 -B factors.py | cmp - factors.json
~~~
