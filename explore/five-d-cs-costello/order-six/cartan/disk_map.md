# A single disk with an exact sixth-order value

Number the disks from zero in [the planar enumeration](../planar/triangle/tri.py).
Write $T[i]$ for the entire oriented contribution of disk $i$ to
[$T_6(1)$](../planar/triangle/README.md#disk-formula), with the
factor $\pi^{-3}$ included. Then
$$
\boxed{T[1385]=
 \frac{66299461}{13791878100000}
 -\frac{198413239}{1506440871936000}\pi^2
 -\frac{741019}{20404701757440}\pi^4.}
$$
In particular $-303044261<10^{16}T[1385]<-303044260$.
This identifies the entire known sixth-power derivative in
[the 188-graph subtraction](shift.md#exact-subtraction) with a **single**
unweighted disk. The derivative itself was already known.

The twelve disks in the following table also have signed bounds.
Each sign is for the **sum within the row**. The right columns
enclose $10^{35}\pi^2$ times its absolute value, with the upper
column in units of $10^{24}$. Thus disk 1150 is strictly negative
and disk 873 is strictly positive.

| Trivalent index | Disks | Sign | Strict lower bound | Upper bound divided by $10^{24}$ |
|---:|---|:---:|---:|---:|
|97|1000, 1782|−|32011473971248775851020927198|185445|
|106|1150|−|19547333488035344296972389833|121496|
|204|592, 1468|−|133901626337584299440882237096|694022|
|232|873|+|5398717921972183380067542276|26280|
|286|590, 1466|−|76104977886942215263589203342|407417|
|292|1147, 1384|−|41734638828831107632682148459|207725|
|295|549, 2002|+|6257538059721187107855583905|32080|

The sum over these twelve disks is strictly negative. There are
84 more supported disks, in 31 trivalent classes. The
[odd moments](disk_split.md) now give strict individual signs
within each of the five pairs. A [three-loop factorization](three_cut.md)
settles the additional disk 1055, leaving 83 disks beyond these tests.

## Matching forms with their signs

Start with all 2,530 disks and apply [the support test](../planar/triangle/support.md).
For each of the 97 survivors form the ordinary graph whose vertices
are triangles, adjacent across internal chords. The three triangles
on the boundary have degree two. Forget the planar embedding
and the boundary ordering for the graph isomorphism test.
Each graph matches exactly one of the 39 indices with nonzero
sixth-power velocities in [the trivalent formula](soft.md#explicit-six-loop-formula).
The [complete partition](disk_map.json) also records the size
of the automorphism group of each such graph.

Fix one isomorphism. Keep the directed edges and order of the
trivalent representative. Let $B$ be its tail-positive incidence
matrix with row 12 omitted. If the tail triangle traverses its
common side from $a$ to $b$, give that edge the row
$\mathbf e_a-\mathbf e_b$ in a matrix of nine columns, where
$\mathbf e_a$ denotes a coordinate row on the disk vertices.
Call its three boundary columns $R$ and the remaining six
$C^{\mathsf T}$. Then
$$
 BC^{\mathsf T}=0,\qquad
 \left|\det\binom B C\right|=\det(BB^{\mathsf T})>0.
$$
The second check gives an integral cycle basis. Indeed a fundamental
cycle basis gives this absolute determinant by the complementary
spanning tree minors, and the ratio is the lattice index.

Let $\epsilon$ be the sign of the permutation from trivalent edge
order to the sorted internal chords. The overall sign is
$$
             s=\sigma\,\epsilon\,\operatorname{sgn}\det\binom B C .
$$
Here $\sigma$ is the [disk orientation](../planar/triangle/README.md#orientation-and-the-four-point-equation)
in sorted order. Permuting length coordinates contributes
$\epsilon$ to the oriented radial volume. Switching to the
positive trivalent cycle basis changes the Pfaffian by the sign
of the cycle basis change, and the two holomorphic blocks
contribute the square of this sign.

Let $P$ have rows $(0,0),(1,0),(0,1)$. The trivalent route matrix
$f$ has columns the positive unit paths from 10 and 11 to 12.
The incoming convention uses $-f$. Solve for the two by two
matrix $A$ by the last two rows of
$$
                   BRPA=-Bf .
$$
Check all rows and $|\det A|=1$. Recombining the two coordinate
components in the disk formula by $A$ therefore has determinant
$(\det A)^6=1$ on the holomorphic volume. The two particular
routes $RPA$ and $-f$ differ only by a constant cycle flow, so their
length derivatives coincide after solving for the harmonic current.
For the inserted velocity, differentiate the disk route at **fixed**
$A$. Moving corner 1 in direction $(1,0)$ thus supplies
$$
                    sR_{:,1} A_{0,:}
$$
with zero-based indices. This formula uses the full particular
velocity, including its cycle part.

Average these signed velocities over all isomorphisms from a
given disk. Every map gives the same integral by the change of edge
coordinates just described. Then sum over all disks of one index.
The [rational check](disk_map.py) recovers the trivalent velocity
$W[6]/D$ for each of the 39 indices, up to precisely the following
harmless differences. With no critical region compare every entry.
With one critical region compare all edges internal to it, taking
the bracket with the interior external momentum when there is one
external flag in the region. The [scale tangent argument](soft.md)
annuls every discarded difference pointwise. Thus **each class sum**
equals the integral in (3) of that formula for its index alone.

There is also a representative for the whole class using **any
single member and any isomorphism**. Move all three boundary
corners radially about their centroid. With $n$ the graph
automorphism order, the velocity
$$
       \frac{3s}{n} R
        \left(P-\tfrac13\mathbf1_{3\times 2}\right) A
$$
passes exactly the same comparison with $W[6]/D$ for every map.
Here $\mathbf1_{3\times 2}$ has all entries one. This second
identity does not imply equal shares for individual disks under
the original one-corner motion.

## Removal of known terms

Apply the identical velocity test to the [shifted stream](shift.md)
using its last row and its own denominator. Its 38 leading terms
agree individually with their original counterparts. Only index
1014, represented by disk 1385 alone, has disappeared. The shift
matrix leaves the last row unchanged. Subtraction of the two
trivalent formulas therefore gives exactly $T[1385]=Z_6$, the
last entry of the known derivatives. Equivalently its coefficients
are six times the difference of the last shifted finite part and
the [planar finite part](../planar/triangle/README.md#disk-formula).
The alternating sums with 40 and 41 terms for
$4(\arctan(1/2)+\arctan(1/3))$ bound $\pi$. The displayed polynomial
decreases for positive arguments and both endpoints give the same
floor.

The [folded stream](fold.md) preserves another 31 indices
individually. The remaining seven are exactly the active indices
of the [marked subtotal](holder.md#support-and-sign). Each is carried
by its own distinguished triangle, so its class of disks has sum
$J_j/\pi^3$ in the notation there. The table follows directly from
[the lower](gaussian.json) and [upper](holder.json) bounds.
For the union of the twelve disks, denoted by $S$, this gives
$$
244940050512641742485146905928
 < -10^{35}\pi^2\sum_{i\in S}T[i]
 <1604448744018306629512076873819.
$$

## Replay

Generate the three line streams as in [soft](soft.md#explicit-six-loop-formula),
[shift](shift.md#formula) and [fold](fold.md). Their digests are
checked before use.

~~~sh
python3 -B disk_map.py /tmp/cartan-six.jsonl /tmp/shifted.jsonl /tmp/fold.jsonl | cmp - disk_map.json
~~~
