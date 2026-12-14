# The exact number of share moments for every five-loop three-dimensional graph

[Complete table and inverse matrices](share_complete.json) ·
[Assembly](share_complete.py) · [Direct coefficient proof](share_exact.md) ·
[Independent grounded calculation](../../../notes/reviews/2026-12-13-share-ranks.md)

## Theorem

On each of the [410 original graphs](../fiveloop/enum_d3.json) use the
supported unit frame and orientations of the [current convention](README.md#current-and-orientation-conventions).
Suppress the four bivalent vertices. Call the twelve total resistances
$R_e$ and the four cumulative fractions of resistance to the left of the
marks $s_j$, $0\le j<4$. The marks are vertices $8+j$. Orient each chain
from smaller to larger endpoint and order any two fractions on the same
chain accordingly. Use eleven log ratios of total lengths and the four
ordinary shares as positive volume coordinates.

As the positive lengths vary, let the **share space** be the rational span
of the resulting current densities as polynomials in the four shares,
taking rational length ratios. Its dimension is the entry at the original
graph index in the [rank list](share_complete.json). Equivalently this is

1. the least number of products of a function of lengths and a function of
   shares whose sum represents the signed bare density, and
2. the rank of the linear map taking a share polynomial to the result of
   integrating the density against it, leaving the lengths unintegrated.

Tests of total degree at most eleven attain that rank. All the tests can
be made from original edge-current words of length at most eleven with
coefficients rational in the lengths. **Every finite insertion** reduces
at this stage to these same marginal functions. The rank refers to
arbitrary polynomial tests independent of the lengths. No independence
of integrated periods is claimed.

The sum of the 410 dimensions, counting graphs separately, is **48,752**.
Thirty graphs have rank one. The largest rank is **555**, on graphs
315, 316, 407, 408 and 409. The six disjoint parts of the proof are

| Upper bound attaining the lower rank | Graphs | Sum of dimensions |
|---|---:|---:|
| [Two-edge cuts](../../../notes/reviews/2026-12-13-current-cuts.md) | 69 | 935 |
| [Harmonic potentials, faces and cycles](../../../notes/reviews/2026-12-13-share-faces.md) | 228 | 19,980 |
| [Three marked spokes](../../../notes/reviews/2026-12-13-current-stars.md) | 17 | 1,856 |
| [Loaded triangles](../../../notes/reviews/2026-12-13-current-triangles.md) | 3 | 185 |
| [Loaded squares](../../../notes/reviews/2026-12-13-current-squares.md) | 2 | 92 |
| [Full resistance coefficients](share_exact.md) | 91 | 25,704 |
| **Total** | **410** | **48,752** |

## From original currents to the length and share columns

On a chain $e$ write $Y_e$ for the resistance-weighted mean of its
oriented segment currents. The first three source vectors $\lambda_j$
are the unit vectors and the fourth is their negative sum. At a mark of
share $s_j$ the current jumps by $\lambda_j$. The last segment therefore
has current
$$
 L_e=Y_e+\sum_{j:e_j=e}s_j\lambda_j ,
$$
where $e_j$ is the chain containing mark $j$. The mean current sees
$(1-s_j)\lambda_j$ at the initial endpoint and $s_j\lambda_j$ at
the final endpoint. All the earlier segments follow by subtracting
the appropriate jumps.

Let $C$ have the five fundamental cycles as rows with identity on
the five chords. Write $C_e$ for its column at chain $e$. Use $R$ also
for the diagonal matrix of resistances and put $M=CRC^{\mathsf T}$.
The mean currents have zero voltage around every cycle, $CRY=0$.
The last segment currents $L$ have divergences independent of shares
and lengths, since they place each source at the initial endpoint.
Their differentials are therefore $C^{\mathsf T}$ times the chord
differentials. Leaving just the five last chord segments off the
expanded tree gives a valid original choice of chords.

Differentiate the voltage equation. In the fifteen chord outputs
the columns for $\log R_e$ and $s_j$ respectively are
$$
 -R_e M^{-1} C_e\otimes Y_e,\qquad
 R_{e_j} M^{-1} C_{e_j}\otimes\lambda_j.
$$
Fix the twelfth length. Each mean current is affine in the shares
by the effective injection rule. For rank, remove the invertible
common row operation and nonzero column scales independent of the
shares. This gives exactly the transpose of the matrix in
[the cycle calculation](share_rank.cpp). A change of tree or chart
contributes at most another factor independent of the shares.
The Jacobian already computes the volume form, so no segment factors
are to be applied a second time.

Only eleven columns depend on shares. Each $s_j$ occurs in the
five-dimensional subspace of outputs with direction $\lambda_j$.
Its own share column already occupies one dimension there. Thus
the total degree is at most eleven and each separate degree at most four.

## Two lower bounds and the upper bounds

[The first bound](share_space.py) sizes the evaluation matrices.
Two marks on one chain give a fourth power of their difference,
since at coincidence a dipole direction loses all five length
entries and the restricted share columns span only one dimension.
For marks on parallel chains the code uses the weaker third power
from loss of five rows with two available share columns. For any
$m$ marks supported on only $h$ vertices along a face, at least
$m-h$ independent directions vanish after combining their injections.
Hence the determinant vanishes to order at least $5(m-h)-m$.
After removing known factors, a tensor basis of the polynomials
$s^a(1-s)^{d-a}$ imposes these endpoint orders. Exact elimination
of powers above the total degree limit gives upper sum 56,053.
The [grounded proof](../../../notes/reviews/2026-12-13-share-ranks.md)
details the face argument. The sharper harmonic proof also treats
infinite shares, internal cycles and parallel transfer.

[The first evaluation](share_rank.py) uses 17,358,931 determinants
modulo 1,000,003. It superposes the eight responses to a unit
injection against vertex 7 using tree flows corrected by the five
cycle voltage equations. A separate calculation grounded at a
vertex uses 17,244,775 determinants modulo 65,521. It checks 1,230
full original Jacobians over the rationals. The two lists of
410 lower bounds agree entry by entry. The samples can lie outside
the ordered domain. Every nonzero minor after reduction proves
a rational minor nonzero by clearing its invertible denominators.
A nonzero polynomial cannot vanish on the open domain of positive
lengths and strictly ordered shares.

The last column of the proof table uses sharp upper bounds over the
rationals. The first five methods settle 319 graphs. For the last
91 we check all 30,061,612 length groups of the original minors.
[The assembly](share_complete.py) enforces disjointness and equality
with both sets of lower bounds for every index.

## Optimal integration over the four shares

Write $D(R,s)$ for the signed current density, $\Omega$ for the product
of ordered share simplices and $d$ for the exact rank on this graph.
Choose $d$ independent specializations $p_i(s)=D(R^{(i)},s)$ at
positive rational lengths. They exist by the minor argument. One
can enumerate rational lengths and retain independent rows until the
known dimension is attained. Conversely any representation with $k$
separated summands can span at most $k$ independent specializations.
The same argument works over the reals since the basis and
coefficient identities are rational.

Form the rational Gram matrix and marginal functions
$$
 G_{ij}=\int_\Omega p_i p_j\,ds,\qquad
 m_i(R)=\int_\Omega D(R,s)p_i(s)\,ds .
$$
The matrix is positive definite since a nonzero polynomial is
nonzero on an open subset. Testing a linear dependence of the $m_i$
on the chosen lengths gives the corresponding dependence of rows
of $G$. For any polynomial $W(R,s)$,
$$
 \int_\Omega D(R,s)W(R,s)\,ds
 =\sum_{i,j}m_i(R)(G^{-1})_{ij}\int_\Omega p_j(s)W(R,s)\,ds .
$$
This proves minimality and sufficiency over constants for length-independent share tests. On $0<s<t<1$ the
monomial $s^a t^b$ integrates to $1/((a+1)(a+b+2))$. A single
share gives $1/(a+1)$. No additional period appears. Each original
current is affine in shares with rational length coefficients,
so $W$ can be any finite word, with arbitrary directions and signs.

There is a particularly short inverse for implementing the tests.
In the five cycles and three directions,
$$
 CRL=\sum_{j=0}^3 (C_{e_j}\otimes\lambda_j)\,R_{e_j}s_j .
$$
A nonzero density implies independence of these four columns.
In fact all 410 chosen four-row minors are unimodular, 204 of
determinant $-1$ and 206 of determinant $+1$. The table records
the four row indices in cycle-major order starting at zero,
the determinant and its full inverse in mark order. Multiplying
the selected entries of $CRL$ by that inverse and dividing the
resulting entries by $R_{e_j}$ gives each $s_j$ exactly.
This implements the tests above in the original slots without
changing the length-dependent coefficients into constants.

For absolute convergence, the [finite tree expansion](README.md#a-finite-absolutely-convergent-sum)
applies already in the original chart. Each $p_i$ is bounded on
the closed share domain. The unit-frame currents are bounded by
one by their spanning-tree averages, since each direction is a
single source and sink. Thus each $m_i$ is absolutely integrable
in the log ratios, and the remaining factor for any finite word
is uniformly bounded. The displayed reduction may be integrated
term by term with the inner share integrals kept together. The
claim does not require integrating the separate inverse powers
in the implementation of $s_j$. General balanced supported frames
follow by the determinant and slot contractions in the original
convention, with singular frames covered by polynomiality.

## Insertions at all word lengths

The [homogeneous ideal calculation](share-hilbert/README.md) determines
the span of the share polynomials after multiplication by arbitrary
original currents, separately at each length. An [independent
direct sum proof](../../../notes/reviews/2026-12-13-share-cones.md)
computes all 410 series by a partition into polynomial cones.

## Replay

From this directory with Python, python-flint, NetworkX and a C++17 compiler,

~~~sh
python3 -B share_space.py | cmp - share_space.json
python3 -B share_rank.py | cmp - share_rank.json
python3 -B share_exact.py | cmp - share_exact.json
python3 -B share_complete.py | cmp - share_complete.json
~~~

The third command expands all 91 original minors. The fourth compares the
saved ranks and recomputes all 410 inverses. Each linked review includes
its independent replay. The calculation concerns share integration before
the eleven remaining log ratios. The separate bare and first-current
period counts stay unchanged.
