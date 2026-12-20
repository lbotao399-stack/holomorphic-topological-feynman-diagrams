# Numerical dimensions of the named star-period spaces, using the external Hoffman theorem

## External input and scope

We use the numerical Hoffman-basis theorem stated in the [OpenAI preprint distributed December 11, 2026](https://github.com/openai/math/tree/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026), and [Andrew Sutherland's MIT verification report](https://math.mit.edu/~drew/leopoldt/#hoffmanbasis) for the statements in the pinned `HoffmanBasis.lean` challenge. The external report distinguishes statement comparison from a proof of every assertion in the paper. The exact statement we use is `HoffmanBasisOver` over \(\mathbb Q\) and \(\overline{\mathbb Q}\): all numerical Hoffman words in 2 and 3, including the empty word, are linearly independent across weights, and the words of a given weight span that weight of ordinary MZVs. Its definition uses strictly **increasing** positive indices, so reverse the word when comparing to the **descending** nested sums in this repository. Word reversal permutes the Hoffman list and does not affect dimensions. The same checked challenge also states joint algebraic independence of standard \(\pi,\zeta(3),\zeta(5),\ldots\), but the present rank proof uses the basis theorem directly and does not need that stronger-in-a-different-sense conclusion. These are external results, not results proved in this repository or a claim about community consensus.

Without that numerical theorem, the period calculations and their rational matrices are still valid exact expressions and formal rank certificates, but a nonzero formal coordinate in a named spanning list by itself would not settle numerical independence. With the theorem, weights are a direct sum and ordinary Hoffman coordinate comparisons prove numerical \(\mathbb Q\)-rank.

## Exact coordinate audit

The ordinary Data Mine reductions (not numerical fitting) are used to map all displayed generators and all the Hoffman candidates at the required weights to the same formal BBV coordinates, then solve for every generator in the Hoffman basis and verify zero residual. The `--coords` switch of `period_external_hoffman_rank_replay.py` emits each exact Hoffman vector. The four pinned sources are [mzvlow.h](https://www.nikhef.nl/~form/datamine/mzv/complete/mzvlow.h), and the compressed [weight 11](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv11.prc.bz2), [weight 12](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv12.prc.bz2), [weight 13](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv13.prc.bz2) ordinary tables. All file hashes are validated in the replay. Binary-word duality recovers entries omitted by the table convention. The proof does not assume numeric linear independence of the BBV symbols: a formal minor together with the exact verified Hoffman change of coordinates proves that the Hoffman vectors are not dependent. The relevant nonzero ordinary-coordinate minors are:

| Weight | Rows | Two ordinary coordinate columns | Exact minor |
|---:|---|---|---:|
| 8 | \(\zeta(3)\zeta(5),P_{6,4}\) | \(\zeta(3)\zeta(5),\zeta(5,3)\) | \(-6912/5\) |
| 9 | \(\zeta(9),\zeta(3)^3\) | same | \(1\) |
| 10 | \(\Omega_{10},\mathcal B_{1,1,0}\) | \(\zeta(3)\zeta(7),\zeta(7,3)\) | \(-730944/7\) |
| 11 | \(C_{11},\mathcal B_{1,0,1}\) | \(\zeta(5,3,3),\zeta(3)^2\zeta(5)\) | \(5159780352\) |
| 12 | \(\mathcal B_{2,0,0},\mathcal B_{1,2,0}\) | \(\zeta(6,4,1,1),\zeta(9,3)\) | \(-642105999360\) |

The rank replay also verifies every singleton's nonzero Hoffman vector, including \(W_9\) and \(\mathcal B_{1,1,1}\) at weight thirteen. Definitions of \(W_9,\Omega_{10},C_{11}\) and the ordinary evaluations of the other slots are in their respective exact period notes.

## Consequences for the already established graph families

- The four-star six-generator and seven-generator displayed spaces have numerical dimensions **six** and **seven**, respectively, on the stated scopes where the exact graph witnesses attain them. Their generators occupy distinct weights (0,3,5,6,7,8, and optionally 9). This does not change low-\(q\) exceptions or the requirement of the stated hub-edge pattern.
- The displayed five-star eleven-generator space has numerical dimension **eleven**: the singleton weights \(0,3,5,6,7\) contribute five; weights 8 and 9 contribute two apiece; weights 10 and 11 contribute one apiece. The exact graph rank certificates attain all eleven for two or three extra hub edges beginning at the proved \(q=4\) ranges. This is not a claim that any class with a missing extra-edge condition attains the same dimension.
- Starting from that **named eleven-generator list**, the two new computed six-star universal moments add two dimensions (a weight-ten direction independent from \(\Omega_{10}\), and the first listed weight-twelve direction). The seven-star cubic adds a weight-eleven direction independent from \(C_{11}\). The eight-star quartic adds a second weight-twelve direction independent from the bare six-dilogarithm moment. The nine-star computed degree-five invariant adds a weight-thirteen direction. On including these named numbers in sequence the dimensions are **13, 14, 15, and 16**, not dimensions claimed for the entire period spans of the higher graph families. Ordinary residues and as-yet-not-ordinarily-evaluated slots may give additional directions, and a formal graph coefficient in an unevaluated residual direction is not a separate numeric dimension assertion.
- Over \(\overline{\mathbb Q}\), any *nonzero homogeneous positive-weight ordinary MZV value* in these evaluations is transcendental by independence from the empty word. Thus each of the new explicitly evaluated universal moments in the preceding item is transcendental on the stated external theorem. More generally, a computed rational combination of homogeneous weights with a nonzero positive-weight Hoffman component is transcendental even when it has a rational constant part. This consequence does not apply just from a level-two word length or from qualitative ordinary-MZV membership alone; it is not asserted for the unresolved weight-14/15/16 slots.


For a concrete scalar graph, the six-loop \(K_{3,3}\) with two hub edges and \(q=3\) lexicographic indices \((1,2,1,1,1,2,2,2,2,2,2)\) was independently reduced earlier to
\[
 -\frac14-23\zeta(3)+35\zeta(5)-9\zeta(3)^2+\frac{21}{4}\zeta(7).
\]
This particular period is transcendental under the external theorem, either from its nonzero weight-seven Hoffman component or directly from joint algebraic independence of odd single zetas. Thus exact graph computation can certify transcendence of a concrete Feynman period by exposing its nonzero MZV components, even though it does not newly prove irrationality or algebraic independence of the odd zeta values themselves.
