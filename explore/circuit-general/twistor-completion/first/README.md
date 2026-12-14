# First twistor currents and small sets of original edges

For the 424 nonzero tensors at the first three levels, see
[paired directions](paired_directions.md), the [independent matrix calculation](../../../../notes/reviews/2026-12-13-paired-directions.md),
[all 27 common cuts](../../../../notes/reviews/2026-12-13-nine-fields-424.md) and
[the complete cycle fields](../../../../notes/reviews/2026-12-13-cycle-all.md).

Use the [historical table](../kernels.json), preserving every oriented
edge, source entry and component. The [121 tensors](first.json) give all
5,808 first moments for the nonvanishing class R1 graphs with
tetrahedral scalar core. The [class B calculation](../../five-loop-twistor-polynomial/README.md)
gives another 28 tensors. Nine R1 graphs and one class B graph
have identically vanishing historical densities. Together these
cover all 7,632 first moments of the 159 historical tetrahedral
graphs. Use the positive
current convention, so a displacement derivative carries the
opposite sign. Data are indexed by graph, original edge starting
at zero, component starting at zero, and channel $1,\zeta(3)$
in that order. The source vectors can also be transformed together
by any rational three by three matrix. Transform the free current
index in the same way and multiply by the fifth power of its
determinant, directly from the five cycle rows per component.

For every one of these 121 R1 graphs and **any sequence of nonzero rational
directions**, at every positive length, the corresponding moments
on just six edges chosen per graph with repetitions allowed span
$\mathbb Q+\mathbb Q\zeta(3)$. At first order three edges already
suffice in every such direction. Here are the
[exact witnesses](readers.json). The table gives the first six examples,
with two disjoint parallel pairs of lengths $(1,3)$ and $(1,3)$
after series compression. The fourth column lists the single
additional edge required for the stronger algebraic test below.

| Graph | First triple | Prime | Added edge | Six edges for all lengths |
|---:|---|---:|---:|---|
| 56 | 0,1,3 | 13 | 8 | 0,1,3,8,12,13 |
| 58 | 0,1,3 | 13 | 8 | 0,1,3,8,12,13 |
| 60 | 0,1,3 | 29 | 12 | 0,1,3,12,13,14 |
| 61 | 0,1,3 | 13 | 12 | 0,1,3,12,13,14 |
| 62 | 1,3,4 | 31 | 11 | 1,3,4,11,12,14 |
| 63 | 0,1,3 | 19 | 7 | 0,1,3,7,11,12 |

The [common-index theorem](uniform.md) gives three, four and
eight indices independent of the graph for rational first rank,
algebraic first rank and constant padding respectively. A separate
[recovery theorem](recovery.md) treats the stronger problem of
determining every scalar current from a single set of indices
across all 555 graphs.

For [all 196 nonzero R1 graphs](level_one.md) the least common
set for first rank in every rational direction has three indices.
Nine suffice at every positive length with constant padding,
and eight cannot do so. The [independent cut census](../../../../notes/reviews/2026-12-13-level-cuts.md)
checks the complete lists.

The [four-spoke theorem](four_spokes.md) completes all 191 historical
four-spoke inputs. The first four labels in the ordered list
$0,1,3,4,6$ work over the rationals. All five are needed over
the reals and suffice over the algebraic closure. With the bare
row supplied there is a separate [cycle criterion](../../../../notes/reviews/2026-12-13-cycle-r24.md).

The [five-spoke theorem](five_spokes.md) covers the remaining 120
graphs. Across the 117 nonzero charts five original edges suffice
for rational directions, and six are necessary over the reals.
The unique six-set over the algebraic closure works for every chart.

A [single matrix](universal_norm.md) now works across all 533 nonzero
graphs. Four fixed linear combinations suffice for rational first
measurements and six over the algebraic closure. Eight recover
every edge current pointwise. The [independent calculation](../../../../notes/reviews/2026-12-13-norm.md)
also classifies simultaneous exceptional directions.

When reading only [original labels](raw_seven.md), seven are necessary
and sufficient over the reals. The [field calculation](edge_fields.md)
gives selections of five and six labels with first exceptional degrees
four and ten respectively.

## Prefix moments

Let $n=5$, $H=3$. Compress the 16 edges to their ten maximal
chains, using the [series convention](../../series-fibres/DERIVATION.md)
with original cycle matrix $C$, resistance totals $R_j$ and
barycentric fractions $x_{ji}$. Write $c_j$ for the cycle column
of a chain oriented along its traversal. The cycle determinant
is $U=\det(\sum_j R_j c_j c_j^{\mathsf T})$, and the original
radial density $D$ gives the polynomial $P=U^8 D$.

For each internal vertex $v$ of chain $j$, let $b_v$ be the sum
of the fractions preceding it, and set $b_0^*=1$ for the
unweighted slot. Integrate $P$ and $b_v P$ over all six independent
fraction coordinates, using ordinary simplex measure and leaving
out the resistance Jacobian. These **seven** polynomials suffice
jointly for every first moment. Indeed let $y^0$ be the fixed
tree routing of the original sources. Its mean on chain $j$ is
$$
 m_j=s_{j,\mathrm{last}}y^0_{j,\mathrm{last}}
            -\sum_{v\text{ internal to }j} b_v\lambda_v ,
$$
since each internal injection increases the traversal flow by
that amount. The sign $s$ converts stored to traversal direction.
All original currents are $y_e^0-C_e^{\mathsf T}Z$, where the
matrix of loop corrections satisfies
$$
 Z=\frac1U\sum_T \left(\prod_{j\in T}R_j\right)
              (C_T^{\mathsf T})^{-1}m_T .                    \tag{1}
$$
Here $C_T$ has columns $c_j$ for the five chains in $T$ and
$m_T$ has the corresponding five rows. Take precisely the
invertible $C_T$, each unimodular by the fundamental cycle basis.
Indeed the voltage equations give
$(\sum_j R_j c_j c_j^{\mathsf T}) Z=\sum_j R_j c_j m_j$.
Cramer's rule and Cauchy–Binet give (1), since replacing one
column introduces the corresponding replaced minor of
$C_T^{\mathsf T}$ on the right. In particular the constant
routing term is retained, on every edge.

The [numerator calculation](moments.py) applies the
[reciprocal support](../../series-fibres/RECIPROCAL.md) separately
to the seven polynomials. Multiplication by $b_v$ has no resistance
degree, so every original bound in the ten totals still holds
before integrating over fractions. The total fraction degree is
at most ten, with degree at most five on a single simplex. The
degree-five rules already used in the [bare census](../README.md)
therefore suffice on individual blocks. Use the **degree-ten**
joint product reduction, preserving every difference term of
total level at most five. Evaluate every slot on the original
homogeneous support using the [geometric interpolation](../geometric_interpolation.py).
The joint denominator uses the complete degree-ten, block-five
monomial set of [simplex moments](../joint_denominator.py).
The previous Cauchy bound on the integral applies unchanged
before clearing denominators because $0\le b_v\le1$ on the
simplices. Scale the integer bound by the exact ratio of the new
and old denominators. Stop only once the product of primes
strictly exceeds twice this new bound. At each prime all seven
polynomials are tested at another conductance vector.

For the first six graphs this gives 74,015 candidate exponents
per graph, 756 joint quadrature nodes and 78,458 nonzero
seven-entry rows in total. Each graph uses 99 terms of (1).
Over the full 121 graphs there are 9,672,095 candidates,
2,141,015 nonzero rows and 221,081,600 products of nonzero
rows with cotrees. There are 27 cases with 99 cotrees and 94
with 104 cotrees.

The [channel calculation](channels.py) uses the power vector
$4+L_j-\beta_j+\mathbf1_{j\in T}$ at denominator power nine
for reciprocal exponent $\beta$ and chain length $L_j$.
This includes the full series Jacobian. Apply the four series
and parallel beta factors before the
[exact tetrahedral period](../../twistor-wheel-periods/wheel_terms.py).
All powers stay strictly between zero and nine. Each beta ratio
has denominator dividing $7!$. Integer arrays use a separate
common scalar denominator for the two final channels.
The unweighted sum over all $T$ must return the independent
bare answer. Both channels of every vertex conservation equation
are checked. Each receipt contains the exact prefix and
cotree digests, the reconstruction bound and the first moments.

## Why three, four and six edges suffice

Let $A,B$ be the two 16 by 3 matrices of rational coefficients
of $1,\zeta(3)$ for the first moments. For a given edge subset
and nonzero direction $w$, losing channel rank means
$(u A+v B)w=0$ on that subset for some projective pair $[u:v]$.
On each stated triple the cubic determinant of this pencil is
irreducible over the rationals. The [test](readers.py) divides out
content and excludes every root including infinity modulo the
indicated prime. Thus no rank loss occurs over the rationals, or
over any number field of degree prime to three. Two edges could
never suffice because two rows of $A$ have a common rational
kernel vector.

Adding the fourth edge gives a second nonzero cubic which is not
proportional to the first. They therefore have no common root
even over the algebraic closure, proving uniform channel rank in
that stronger sense. Three rows alone always have a singular
pencil member over the algebraic closure. These rank assertions
concern coefficient matrices.

On the six edges the cycle columns have rank three. The six
rows of interleaved $A,B$ have rank six by the stored determinant.
Three independent relations on the cycle columns give three
independent constant vector combinations of currents. Indeed they
kill the correction $Z$ identically, and any dependence of the
constants would kill a combination of the six integrated rows.
After applying any nonzero direction at least one such constant
is nonzero. Using the first triple in the first slot, pad every
further slot with such a constant expressed through the six
edges. Expansion realizes both channels with the desired
directions. The opposite inclusion is the
[all-word upper bound](../transfer.md).

Six is minimal for this particular combination of uniform
first-order rank and pointwise constant padding in every direction.
If a set of $k$ edges has cycle-column rank $r$, its constant
combinations lie in the $k-r$ dimensional kernel. Indeed on a
nonzero density chart the chord currents range over an open set
by their Jacobian, so any constant functional annihilates the
cycle variation. Thus $k-r\ge3$ is necessary. If the bare
coefficient pair is $(a,b)$, the rows of $bA-aB$ on that set
have rank at most $r$ by the fixed-routing formula. Uniform
first-order rank forces this matrix to have rank three. Hence
$r\ge3$ and $k\ge6$. This argument concerns the stated padding
method and makes no minimality claim for unrestricted longer
moment identities.

## Replay and checkpoints

Run from this directory with the parent dependencies.
The first command recomputes the 121 graphs or verifies and
resumes existing local checkpoints. The second checks only
the small edge sets and the retained tensor data.

~~~sh
python3 -B census.py /tmp/twistor-first --threads 2 --compact | cmp - first.json
python3 -B readers.py first.json | cmp - readers.json
~~~

The driver selects the 121 nonzero historical R1 cases with
tetrahedral scalar core before applying optional index limits.
With no limits it runs this entire class. A complete signed
coefficient file is compressed on disk. With the optional
compaction flag, temporary prime arrays are removed only after
their complete recovery from the final signed coefficients has
been checked. Each graph retains these coefficients, its header
and its full output for resumption.
