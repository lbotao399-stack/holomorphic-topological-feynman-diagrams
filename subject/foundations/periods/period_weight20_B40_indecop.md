# Bare weight-20 diagonal: exact lower-cut algorithm and actual complete graph realization

Let \(B_{40}=B(10,1)=-\tfrac12\int F^{10}/(z-\bar z)^2\,d^2z/\pi\). The full ordinary MZV weight is 20 by the branch-jump Mellin algorithm. Its relation to complete actual graph sums is exact, not a leading coefficient: the q5 no-hub-edge ten-star positive simplex mixture is \(-B_{40}/20160\), and the q5 one-fixed-unit-edge nine-star positive simplex mixture with quadratic contrast \((X-Y)^2\) inserted is \(-B_{40}/100800\).

For the motivic indecomposable test use Brown's exact degree-minus-20 derivation \(\mathcal C=D_{17}\circ D_3-D_3\circ D_{17}\), i.e. first cut weight 3 then 17, minus the reverse order. In the lower weight 17 admissible-coordinate basis, \(D_{17}\) is specified by the coefficient of \(\zeta(17)\) in the authenticated BBV ordinary table. The exact column is normalized on the single zeta and kills every lower-positive-weight product by the motivic Hoffman spanning product tests. Therefore the cut commutator kills every lower product at weight 20. This concerns exact lower primitive projections, not an unsupported linear independence assumption about ordinary real zeta values.

## First-jump polynomial

With \(a=\log t,\ b=\log t-2\log(1-t),\ U=2(I_{10}-I_{01})\), use primes for the other square variable and set \(K=U+U'+ab'+ba'\). At zero jump the real dilogarithm block is \(K/2\); its first \(\eta\) derivative is \(-(a+a')\). The symmetric first-jump polynomial, including the prefactor one-half of the dimension-two square integral, is
\[
 -\frac{10a}{2^9}K^9.
\]
Higher odd jump terms insert an explicit positive power of \(\zeta(2)\) times a lower-weight ordinary period, hence cannot affect the derivation. Endpoint constants in the reflected Mellin recursion likewise enter only explicit lower products (aside from the zero-weight empty word, retained). This is a primitive projection, not a full ordinary W20 coordinate formula.

The four-term multinomial expansion gives exactly 220 canonical sectors, sorted by combined degree followed by stable insertion order. Its ordered rational coefficient SHA-256 is `1e997c8d2b6374130daa24e9f4f40e2370b21a1564da109b6d6b94e384886af2`. The reference replay `period_diagonal_modular_oneside_replay.py 10 0 17 first stop` or the independent two-sided `period_diagonal_modular_block_replay.py 10 0 17 first stop` computes a half-open range. The one-sided method combines the inner kernel first via the inner Mellin factors and ordinary HPL shuffle after reflecting the outer variable, as described for B(8,I2). The P3/P17 cut arrays include regularized words and were verified on all admissible binary words.

## Authenticated offline lower column

Primary table: [Nikhef BBV W17](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv17.prc.bz2), 5,046,702 compressed bytes; SHA-256 `f494e25799c8fd02503a4b41ae643a9bb2411eb32aac56d13a2a7fff16d7d918`. The compact extracted rational column is the concatenation of `period_coaction_primitive_W17_exact_column_part1.base64` through `part8.base64`, decoded by base64 then zlib. The exact 16,384-row JSON SHA-256 is `2bfe6f554c41c4fb75d973e48e6003e87c4fa413f363aad1d0ed051e8255cf46`. `period_weight20_B40_exact_input_check.py` verifies exact lower-product annihilation, singleton normalization and safe denominators for \(p=2147483647\), then packs the modular column. The packed column SHA-256 is `3152b378b78d3ebe8792bcb8c7f00bf33da992eb58d24fcaccafae121db48866`; provide it as `MZV_MOD_COL_17` to the range replay. The full compressed table need not be fetched.


## Complete residue and cross checks

The six disjoint half-open chunks are \([0,20):1994154291\), \([20,60):1177462530\), \([60,100):275110807\), \([100,140):754789469\), \([140,180):419590445\), \([180,220):1079824558\), in modulus \(2147483647\). Thus
\[
 \mathcal C(B_{40})\equiv 1405964806\not\equiv0\pmod{2147483647}.
\]
In conventional left function-composition commutator order \([D_3,D_{17}]=D_3\circ D_{17}-D_{17}\circ D_3\), the residue is \(741518841\); the two statements differ only by sign. The exact primitive result follows because all denominators are units at the stated prime. The first chunk was cross-checked by both independent Mellin routes, with subchunks \([0,8):706652357\) and \([8,20):1287501934\); an independently replayed internal overlap \([20,28)\) is \(375547275\). The standalone manifest `period_weight20_B40_indecop_chunk_manifest.py` checks the complete coverage and the ordered sector digest.

The nonzero ordinary motivic quotient applies to the *entire* two displayed physical graph sums, not just their leading bands. The normalized residue certifies a failure of decomposition into strictly lower-weight ordinary products in the motivic arithmetic. A numerical analogue would use an external numerical MZV basis theorem; no ungraded graph independence or unproved irrationality is inferred here.


# Published-basis provenance for the lower column

The lower product tests are useful checks, but by themselves are not a comparison theorem. A linear functional on the rational free space of admissible words can annihilate all the tested product lifts and still be nonzero on the kernel of the map to motivic MZVs. What is needed is motivic validity of the word reductions used to specify the entire column, plus actual basis size.

The pertinent external input is the **complete ordinary two-letter** rational run of [Blümlein–Broadhurst–Vermaseren](https://arxiv.org/pdf/0907.2557), §§5–7: §5 separates the pure ordinary shuffle, stuffle / divergent regularization, and duality run from the additional generalized doubling used for alternating Euler-sum calculations; §6 Table 13 (PDF page 35) records the full exact rational weight-17 ordinary computation. §7 explains that the .prc files are the exact table formatting of these runs, and Figure 2 identifies the MZV complete branch. The authenticated original W17 input is in that branch, not an Euler pushdown file or a modular-only rank report. The ordinary regularized double-shuffle and duality equations are valid motivically; see [Brown, Depth-graded motivic multiple zeta values, §5 and the motivic associator inclusion](https://arxiv.org/pdf/1301.3053). This is the finite-weight use of these relations, not an assertion of their full conjectural completeness.

The Appendix B.1–B.14 generator multiplicities at weights \(2,\ldots,17\) are \(1,1,0,1,0,1,1,1,1,2,2,3,3,4,5,7\). The weight-17 monomial count is 49, by multiplying \(\prod_w(1-t^w)^{-m_w}\): seven single generators and 42 product monomials. Weight 17 of the motivic MZV algebra has dimension 49, by the proved Hoffman basis. Thus the BBV reductions in that finite degree, now interpreted via the same motivic identities, give a spanning set of the known dimension, hence a basis. Extraction of \(z_{17}\) defines a definite rational functional on weight-17 motivic MZVs in this chosen coordinate basis. It vanishes on the 42 products and descends further through the indecomposable quotient (the companion Hoffman product check is an independent quality check, not the logical reason that the word assignments descend).

The seven single generators in Appendix B.14 are \((17),(7,5,5),(9,3,5),(9,5,3),(11,3,3),(5,3,3,3,3),(6,6,3,1,1)\). For a portable provenance audit, verify the exact column is \((1,0,0,0,0,0,0)\) on these words (duality as needed); if the authenticated full original FORM is available one can also parse each homogeneous RHS against the 49 named weight-17 monomials. This latter syntax check is optional redundancy; the core comparison uses the primary provenance and complete pure rational construction. If one cannot authenticate that provenance, state the W20 computation only as an exact modular contraction with a specified BBV column, conditional as a motivic indecomposability witness, rather than silently replacing the missing descent with product-annihilation tests.


The cold replay independently checked the exact lower-column hash, all tested Hoffman products, all seven Appendix B primitive entries, and the homogeneous monomial count 49. In addition it recomputed the initial [0,8) sector with both arithmetic paths, giving 706652357 in each. Full six-sector sums are separately recorded above.
