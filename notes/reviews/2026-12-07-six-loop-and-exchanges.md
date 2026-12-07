# Exact six-loop and Wilson-exchange continuation

Calculations began at commit `63be615`, recorded score 86.0 after the 7 December audit.
Submission preserves the concurrent main-branch B4 update at `df40c81`, whose
recorded total is 86.25. That separate contribution is not credited again here.
This is an internal AI mathematical and reproducibility review. It supplies
no external peer-review credit. The rubric maxima, original full-mark
conditions, and earlier audit deductions are retained.

## Purely holomorphic six-loop kernel

The [nineteen-edge calculation](../../explore/circuit-general/six-loop-three-dimensions/README.md)
adds a complete geometric kernel on three complex coordinates. It is distinct
from the previously evaluated six-loop families on the real line times two
complex coordinates.

The parent graph is the original three-edge-path subdivision of the complete
graph on five vertices. The selected original cotree edges correspond to six
unsplit core edges. Their oriented cycle minor is minus one. Subdivision
therefore raises the scalar denominator from eight to nine and raises exactly
six scalar powers by one. Their sum is 54, as required for six loops at
denominator level nine. The source degree is 12 from the parent plus six from
the inserted charges, equal to the required 18.

Every original source is included within the declared family: eight old
three-component sources, with six inserted sources on a common line and
overall balance. The old third components are retained in the source forms;
their terms vanish in the full exterior product because the old twelve
one-forms already fill the parent projective directions. This is an exact
identity on the specified source family. The result does not evaluate the
unrestricted polynomial for six independently directed inserted sources.

The complete coefficient reconstruction gives 459,743 nonzero numerator
coefficients. Direct contraction with the inherited complete level-nine
scalar table gives the three rational period coefficients recorded in the
fixture. A separate calculation first builds source-independent integration
weights and then evaluates the original source-dependent determinants at the
interpolation nodes. The latter reconstructs its final three coefficients
with a 279-bit modulus from nine primes, exceeding twice the proved integer
bounds. All three coefficients and all fourteen source vectors agree exactly.

The two integrations share the declared scalar table; they independently
assemble the physical numerator and its period contraction. The scalar table
is inherited evidence, not a newly independent evaluation of its 136,940
periods. Every one of the 683,834 monomial equations is checked in each of the
three channels: 2,051,502 exact equations. Separate scalar indexing checks 67
selected values against the original period interface.

An independent grounded-Laplacian calculation checks 24 complete densities,
513 original child cofactors, 912 original current-component comparisons, and
all 16,369 induced vertex subsets with at least two vertices. Signed rational
inserted charges, nonzero old third components, a zero inserted charge, a
singular old source frame, and an invertible change of the full source frame
are included. The independent reviewer found a tuple/list serialization
mismatch in the saved geometry replay; it was corrected, and the default
replay now passes. No mathematical coefficient changed.

The explicit negative rational interval proves that the displayed kernel is
nonzero without assuming linear independence of zeta values. The unrestricted
inserted-source polynomial, the complete integrated first-current tensor,
and other primitive six-loop cores remain open.

[Source-polynomial review](../../explore/circuit-general/six-loop-three-dimensions/SOURCE_REVIEW.md)

## Six individual Wilson-exchange integrals

The [perpendicular crossing calculation](../../explore/line-defects/4d-cs-crossing/perpendicular-exchanges.md)
integrates all six three-exchange ordering chambers separately. Their scalar
coefficients are two copies of

\[
\frac{1}{z^3}\left(\frac{1}{72}+\frac{1}{6\pi^2}\right)
\]

and four copies of

\[
\frac{1}{z^3}\left(\frac{5}{144}-\frac{1}{12\pi^2}\right).
\]

Their sum is the required \(1/(6z^3)\). The positive original Gaussian
mixture gives a normalized correlation density. The closed angular integral
is checked through its antiderivative, both endpoint limits, and the complete
logarithmic integral. An independent positive-series integration has a
rational tail at most \(1/18432\). The entire arcsine-square series is proved
by its differential equation and symbolic coefficient recurrence, with the
first nine coefficients retained as additional controls.

The six complete color operators are obtained by symbolic-rank matrix-index
contractions and all scalar-generator subtractions. Full integer matrix
contractions at ranks two, three, and four provide separate controls. Their
assembled double trace reproduces the earlier result.

The difference between this exchange operator and the previously established
fusion crossing is a precise remaining target for interacting bulk graphs.
It is not a direct integration of those graphs and receives no such credit.
The new individual ordering values are established at the perpendicular
angle; arbitrary-angle individual ordering values remain open.

## Additional historical twistor value

The [linear-minor coefficient calculation](../../explore/circuit-general/twistor-linear-height/README.md)
evaluates historical graph 58 with all original sources. Its complete
174,684-slot numerator has 22,560 nonzero coefficients. The coefficient
bound follows from the exact linear determinant, the chain simplex volumes,
Hadamard's inequality, and the multivariate Cauchy coefficient formula.
Its prefactor is obtained algebraically from the original constant columns.

The three-prime reconstruction modulus is strictly greater than twice this
bound. The stopping condition is a deterministic uniqueness inequality;
agreement at a few sample points is not its justification. Two rational
chain-fibre integrations and 31 separate scalar integrations check the new
kernel. All 1,013,328 archived coefficient slots across four previous
five-loop cases obey the new bounds, with complete small-polynomial controls
and rational source scaling also checked.

The historical census increases from 135/555 to 136/555. The improved bound
reduces the number of required primes from nine to three on the new graph.
This isolated extra kernel and computational improvement receive no score
increment in this continuation.

## Score decision

| Item | Before | After | Credit |
|---|---:|---:|---|
| A3 | 4.25 | 4.375 | Complete pure three-complex-dimensional six-loop kernel and its declared source polynomial |
| A4 | 3.25 | 3.3125 | Six separately integrated perpendicular cubic exchange diagrams and their complete color operator |
| A2 | 3.75 | 3.75 | Additional historical value recorded; no isolated-value increment |
| A5 | 2.5 | 2.5 | Faster rigorous coefficient certificate recorded; no acceleration-only increment |

All other rows are unchanged. The eighteen scored rows sum exactly to

\[
86.25+\frac18+\frac1{16}=\frac{1383}{16}=86.4375.
\]

The independent internal reviewer agrees that these are conservative partial
increments under the existing A3 and A4 criteria. None of the outstanding
full-mark conditions is declared complete.
