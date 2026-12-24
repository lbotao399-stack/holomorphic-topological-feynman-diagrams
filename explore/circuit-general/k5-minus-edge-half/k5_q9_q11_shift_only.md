# Shift-only closure at the next two positive-deficit K5 poles

Write \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\). The nonpositive-deficit theorem directly handles every convergent orbit except those with all five deficits positive. The q7 shift-only check establishes its complete \(V\) upper bound, starting from known q5 values. Here the ordinary and singly marked dimension shifts alone prove the sharp \(V\) upper bound at q9/2 and q11/2 as well. No contracted-boundary or same-pole position equations are needed at either step.

For lower \(q\) in edge-index notation, put \(\ell_i=\sum_{e\ni i}\alpha_e-2q\). If \(C\) is a cotree and \(T\) its complementary spanning tree, increasing the pole by one and shifting by \(\mathbf1_C\) changes deficits by
\[
d_i^{\mathrm{upper}}=\ell_i+2-\deg_T(i).
\]
Since a tree vertex has degree at least one, any source with \(\ell_i<0\) contributes no surviving positive-deficit coefficient. After discarding these sources, keep ordinary rows and all ten marked rows. Every indexed cotree is counted with its full canonical orbit multiplicity. If a row is projected away, it already contains only analytically resolved upper periods. For any retained row, its lower-period RHS belongs to \(V\) by induction and its discarded upper terms belong to \(V\) by the nonpositive theorem. This is thus a homogeneous coefficient system in the quotient by \(V\).

| upper pole | positive columns | nonempty occurrences | distinct integer rows | minor det mod 1009 | minor det mod 1013 |
|---|---:|---:|---:|---:|---:|
| 9/2 | 123 | 539 | 432 | 985 | 118 |
| 11/2 | 833 | 4,323 | 3,870 | 424 | 517 |

The replay enumerates upper labels lexicographically; lower source labels lexicographically and marks ordinary first, followed by zero-based lexicographic edge indices. Duplicate rows keep their first source tag, and coefficient rows sort by width and then lexicographically. Pivot candidates are scanned in that order. Arithmetic is exact in each finite field, and the same square integer minor is selected by both primes at each pole (its signed determinant residue and tagged source digest are verified). A nonzero residue is an exact nonzero integer determinant certificate, not a probability or a generic support matching estimate. Full rank over characteristic zero follows. Conversely ordinary shifts express every lower period as an upper linear combination. The two independent q5 periods therefore carry the same two-dimensional lower bound through q7, q9 and q11. These are span proofs rather than separate re-evaluations of every old rational coefficient.

## Independent q9 arithmetic control

For lower q7 label 1222222233 and edge mark 7, the projected row has just two positive-deficit targets:
\[
3 I_{9/2}(2233233333)+6 I_{9/2}(2233323333).
\]
Compute the q7 source directly and subtract 17 separately evaluated q9 nonpositive orbit contributions from its marked RHS \(4 I_{7/2}(1222222233)/7\), keeping their cotree multiplicities. The independently obtained exact relation is
\[
I_{9/2}(2233233333)+2 I_{9/2}(2233323333)=
-\frac{367}{161280}\pi^5+\frac{17}{73728}\pi^7 .
\]
It agrees exactly with the two pinned old q9 entries, which are used only to verify the result at the end. This control re-evaluates a specific two-orbit combination, not either entry independently.

As an additional independent exact check, characteristic-zero fraction-free determinant evaluation of the same q9 square integer minor gives 4924686192529637376000. Its two modular remainders agree with the arithmetic certificates. The q11 proof uses the verified nonzero modular minors only; no full integer determinant is asserted for that pole.

Pure singly marked shifts also span the same homogeneous projected row space: the sum of the ten marked rows from a source is six times its ordinary row, since each spanning cotree has six edges. This equality holds before or after projection. The RHS multipliers likewise sum to six by homogeneity, so using ordinary rows in the displayed compact witness does not add an independent identity type.
