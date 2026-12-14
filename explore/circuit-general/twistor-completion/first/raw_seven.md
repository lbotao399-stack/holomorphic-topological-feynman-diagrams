# Seven original edges suffice, six fail over the reals

Read the **same edge labels** on every one of the [533 nonzero historical
graphs](../kernels.json), using the stored orientations and zero-based
order. Contract all selected first currents with the same nonzero
three-coordinate charge on a given graph. We ask for full column rank in
the formal period basis, with no additional bare measurement. At level
$d$ this basis consists of $1$ followed by the first $d$ odd zeta
values starting at weight three. Use $d=0$ for the 81 series–parallel
and 28 polynomial cases. The positive levels contain 196, 167 and
61 graphs respectively.

**Theorem.** Seven labels are necessary and sufficient over the reals.
The [complete real classification](../../../../notes/reviews/2026-12-13-raw-seven-enumerate.md)
gives exactly 237 working seven-sets. Supplying the bare value
reduces the minimum to six, with exactly three choices.
Over an algebraically closed field of characteristic zero exactly 228 of
the 11,440 seven-sets work. The lexicographically first one is
$$
                        0,1,3,6,8,9,11 .
$$
The [complete list](raw_seven.json) uses the original rows with no
change in the measured edges. The [arithmetic theorem](edge_fields.md)
describes what changes when the charge belongs to a number field.

## Dimensions from cuts

For a choice of labels, let $r$ be the dimension of the space of
cycle flows restricted to those labels. Let $h$ be the analogous
dimension when the divergence can be any linear combination of
the three source columns. Delete the selected edges, retaining
isolated vertices. If there are $c$ connected components, then
$$
 r=\#\{\text{selected edges}\}+1-c,\qquad
 h=r+\operatorname{rank}(\text{component source sums}).
$$
Indeed, the divergences of the selected flows must give the
prescribed total on each component. This suffices because the
residual divergence sums to zero on each component and can be
routed on any spanning tree there. The component incidence matrix
has rank $c-1$ since the original graph is connected.

For each charge coordinate and channel, conservation fixes the
divergence to be the corresponding bare coefficient times that
source column. Thus the selected edge rows, regarded as bilinear
forms in the charge and a functional on the channels, span at most
$h$ dimensions. For functionals annihilating the bare row the bound
is $r$. By the [bilinear argument](wheel_rank.md#rank-test-and-sharpness)
we need $h\ge d+3$ and, for $d>0$, $r\ge d+2$ over the algebraic
closure. Testing the positive levels leaves just 228 candidates.

On each of these candidates and each graph the [replay](raw_seven.py)
selects $d+3$ rows. For $m=d+1$, evaluate all order-$m$ minors of
these rows on the triangular grid $(1,a,b)$, $a,b\ge0$ integers
with $a+b\le m$. The square evaluation determinant is nonzero
modulo 2147483647. Each calculation uses only units in denominators
and an invertible channel change as in the [simultaneous linear
measurements](universal_norm.md). The minors span all forms of degree
$m$, so no nonzero charge is exceptional. This checks the level-zero
inputs as well. Each graph record hashes the chosen rows and residue
for every set in order.

## Real exclusion on every six-set

We use three necessary real conditions on a bilinear system with
three charge coordinates.

* Fix a nonzero functional. At least three independent forms are
  needed to exclude a common nonzero charge.
* With two functional coordinates, three forms cannot suffice.
  Their determinant in the charge columns is an odd cubic in the
  functional. It has a zero on the real unit circle.
* With three functional coordinates, three forms also fail. Use the
  cubic determinant in the functional columns as a function of
  the charge.

On R1 use the first test modulo the bare line and the second on the
full space. On R2 use the second modulo the bare line. On R3 use the
third modulo the bare line. Therefore $r\ge3,h\ge4$ on R1 and
$r\ge4$ on R2 and R3. Exactly 1,700 of the 8,008 six-sets survive.

On R3 choose a basis of the five cycles, and express the nine columns
obtained after removing the bare line in that basis. When $r=4$,
the restricted cycle rows span a hyperplane in five coordinates.
Its normal is the primitive generator of the right kernel, up to sign.
Within one graph the normal determines the restricted row space of
the nine columns. A single rank failure therefore excludes every
selection with that normal.

For each recorded exclusion choose four independent rows after
removing the bare line. The four maximal minors of their three
columns are ternary cubics. Their common zeros form a reduced
six-point scheme by the [multiplication matrix check](four_spokes.md#exact-exceptional-schemes).
The trace signatures give the following counts.

| Real zeros | Distinct tests in elimination order |
|---:|---:|
| 2 | 43 |
| 4 | 68 |
| 6 | 15 |

These 126 tests eliminate 1,695 sets. For the remaining five use the
full four columns. The six selected rows span only five dimensions
as arrays of linear forms. Use those five independent rows and the
same multiplication test with quartics, now on the ten monomials of
degree at most three after dehomogenizing. The five trace signatures
give $4,2,4,2,2$ real zeros respectively. Every zero is a rank loss
for the original six rows. This also excludes all smaller sets by
inclusion.

An [independent binary determinant calculation](../../../../notes/reviews/2026-12-13-raw-seven.md)
counts real roots by signed remainders. Its 204 signed tests group
into the 126 above upon identifying opposite normalizations.
It recovers the same five final selections and counts.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B raw_seven.py | cmp - raw_seven.json
~~~
