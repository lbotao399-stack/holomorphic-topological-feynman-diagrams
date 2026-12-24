# Sharp scalar \(K_5\) span at \(q=15/2\)

**Result (20 December 2026).** All strictly convergent positive integer-index \(K_5\) scalar projective periods at \(q=15/2\) lie in \(\mathbb Q\pi^5+\mathbb Q\pi^7\), and both channels occur in the span. The exact census has 66,248 orbits and 7,723,136 labeled inputs. This is the sixth nonempty half-integer pole for this lattice, and **this is a span theorem, not a rational coefficient table for individual orbits**.

The [independent cotree-shift-only proof](k5_q15_shift_two_adic.md) reaches the same sharp span without any same-pole position equations; its two-adic lifting replay is separate from the earlier route below.

## Exact rank reduction

The [direct-sector proof](k5_q15_direct_scope.md) gives 33,055 exact arithmetic inclusions: 19,103 absent-inter-star-edge contexts and 13,952 quadratic numerator contexts. The quadratic Laurent cancellation is proved uniformly by analyzing the three distinct-real-collinear boundary divisors, not inferred from numerical samples or from extrapolating the q13 table. All 28 independent evaluated samples are supplementary to this proof.

The [convergent position integration by parts](k5-position-ibp.md) gives 249,419 distinct projected integer rows after masking these direct columns. Of the 33,193 remaining orbit columns, 16,796 are eliminated by singleton rows and 399 by full-rank two-coordinate cycle components, in waves \(27+52+104,\ 59+64,\ 64,\ 29\). A cycle block is invertible over \(\mathbb Q\) because its slope inconsistency is nonzero modulo 1009. These stages certify membership in the same two rational channels; they need not evaluate the right-hand coefficients.

The residual is 15,998 columns and 145,767 distinct projected rows. The support graph has one 15,982-orbit component and exactly 16 isolated saturated pentagons. GF(2) preselection gives 15,980 original rows; GF(1009) verifies all 15,980 pivots in a sparse Markowitz ordering (maximum pivot width 73). In the remaining 18 coordinates, projection of the unused exact position rows modulo 1009 gives two independent rows on the nonsaturated coordinates. Thus all 15,982 nonsaturated residual columns are fixed in the desired span, leaving precisely the 16 saturated pentagons.

The last 16 rational rank directions can be completed in either of two verified ways:
- The all-order [saturated-pentagon bypass](k5_saturated_pentagons.md) gives a unique marked lower-\(q=13/2\) shift for each target. Its target multiplicity is one; every other term in the marked row is nonsaturated and already in the span.
- The generic [rank replay](k5_q15_rank.py) uses canonical \(q=13/2\) sources and confirms a full 16-column remaining border rank modulo 1009. A [separate exact small-matrix replay](k5_q15_border_check.py) gives integer determinant −8 for those 16 isolated columns, with the [pinned rational lower-source right-hand sides](k5-q15-border-rhs.tsv). The underlying lower right-hand sides lie in the same span by the [exact full \(q=13/2\) calculation](k5_q13_sparse_full.md). A full rank integer matrix modulo a prime contains a full-rank rational minor. The modular operations only certify rank and are not used to approximate or identify individual periods.

Finally the ordinary unmarked cotree shift writes every lower-pole value as a nonnegative cotree sum of convergent upper-pole values. Since the lower span is already \(\mathbb Q\pi^5+\mathbb Q\pi^7\), the upper bound is sharp.

## Replay

From this directory run `python3 k5_q15_rank.py`. The replay calculates the census, direct classification, strict original-chart position rows, singleton and pair-block ranks, sparse modular pivots, the two projected position pivots, and the 16 lower-shift border pivots. For the exact direct sample calculations run `python3 k5_q15_direct_samples.py`. The original [cold rank transcript](k5-q15-rank.log) records the full 15,998 residual rank; no q15 rational coefficient output is asserted.

The unchanged cycle, star, gamma, and perimeter code is anchored to repository commit \(\texttt{a2a2f09724735498075b8050a9ec0b02d33f87c7}\). The universal arithmetic proof for the direct sector and membership proof at this pole do not classify physical numerator projections or settle any higher pole.
