# Marked-q17 pilot for the 1299968274 residual component

Inputs are the pinned 31,220 q19 position seeds and the 494 independently scoped strict-position additions, disjoint; the exact union is 31,714 labels. Their respective seed digests are 251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45 and 9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702. All statements here refer to the scalar period normalization of the earlier strict proofs.

## Constructing and testing marked rows

A lower-pole predecessor is obtained by subtracting one on the six edges of a K5 cotree, checking strict convergence at doubled pole 17, then canonicalizing. The nominated q19 root 1299968274 has 9 such lower orbits. The 13 minimum-one labels in its 32-label actual residual position-ratio component have 222 such lower orbits pooled. All 32 labels together give 773 lower orbits. For a lower tuple a, the ordinary cotree sum U has lower coefficient one, and its edge-j marked part M_j has coefficient 2a_j/17. Generate all 125 original upper shifts before testing convergence and canonicalizing; cutting direct upper and pinned upper terms is valid only in the quotient by the established two-channel span. Retain canonical multiplicities throughout.

The signed strict-position component ratios with respect to root 1299968274 are reconstructed from original rows that have exactly two unresolved terms after the prior actual closure. Every ratio is exact Q, all cycle checks agree, and the entire component has 32 labels. On the initial 222 lower sources, test the span of each set of 11 tagged rows over Q after eliminating all coordinates outside the component. Its nonzero component-only representatives number 78 (4 with two, 12 with three, 62 with four support terms); all contract to zero against these ratios. In the wider per-source test, with the seven below added to the known input, all 773 lower orbits give 219 nonzero retained component-only representatives (47 two-, 25 three-, 147 four-support); every signed component contraction is zero. This is an exact negative on the sum of the individual-source restrictions, not the restriction of their joined rowspace.

For instance the ordinary-minus-mark-row U−M_2 of lower 1178836638 has lower factor 3/17 and only four currently unresolved terms, all coefficient +1, namely 2279937648, 2279937738, 2279946648, 2279946738. Their component ratios are (+1,−1,−1,+1), so it does not anchor the root. This lower label itself is direct (minimum deficit zero), and its basis coefficients (pi^5, pi^7) evaluate exactly to (10200136211/26450539315200, −122865806181/3144603255439360); having its exact value does not remove the cancellation.

A separate bounded cross-source check used all 11 tags for each of the 9 root predecessors and all previously assembled strict position rows with unresolved projected support contained in their marked-support universe. Substitute the 32 exact ratios first. There are 97 distinct marked rows and 356 columns, 105 rows after adding the admissible position rows. Fraction-free primitive integer elimination of nonroot columns gives 87 pivots and zero residual root equation. The only conclusion is that this 9-source cross-source block does not force the root; arbitrary combinations of all 773 sources or positions outside this support remain open.

## Seven actual neighboring gains

The finite 222-source pilot also yields seven individually new q19 two-channel periods outside the 32-label component. The sorted newline manifest `k5-q19-seven-marked-new.txt` has SHA256 e002a6315f010efd72b78fde7d67abc94e888be2217186a7325dc9191d17be09. Neither of the two relative min-lowering target sets gains another member in this pilot. The exact added periods and mapped lower RHS are:

| q19 label | Nonzero lower RHS |
|---|---|
| 1289973954 | (16/17) times q17 label 1268872458 |
| 1289973963 | (16/17) times q17 label 1268872368 |
| 1289973972 | (16/17) times q17 label 1268872278 |
| 1289988372 | none |
| 2288838882 | none |
| 2288928828 | none |
| 2378793882 | none |

The first three are single original marked rows at edge #9. Each normalized RHS has 22 pinned positive upper terms and 52 nonpositive direct upper terms. The other four use M_3−M_4 of lower label 1178827728 and at most two original strict position rows. Its two marked lower weights agree and cancel exactly, not merely modulo the span. The original row combinations, signs, and complete unprojected lower-plus-upper RHS coefficients are in `k5_q19_marked_seven_witnesses.py` and `k5-q19-seven-marked-rhs.tsv`; RHS body SHA256 0ad85636e3ebe9f8ddf5275fb2f12dc09117b6098f38c23542ce9db43f30d38b. The independent union–find verifier checks all 1,022 proper edge-subsets on each of 314 unique original lower and upper tuples. Every non-target upper term is either pinned or direct. The three nonzero lower inputs are themselves direct (minimum deficit zero), with cold exact basis pairs:

| q17 lower label | pi^5 coefficient | pi^7 coefficient |
|---|---:|---:|
| 1268872458 | 288104345/145747869696 | −77295563471/385928581349376 |
| 1268872368 | 10793415571/25190989824000 | −37231240487/857619069665280 |
| 1268872278 | 390426599/714164561510400 | −1937573/35734127902720 |

These lower coefficient evaluations do not provide the numerical basis pairs of the seven upper values because some of the pinned upper terms have only span certificates. Cumulative actual count in the union after the pilot is 31,721. No label in the blocked 32-component was added.

Replays: `k5_q19_marked_component_pilot.py <prior seed manifest>` reconstructs the ratios and all exact counts, including the nine-source mixed block; `k5_q19_marked_component_wider.py <prior seed manifest> <494-label manifest>` checks the full 773 source-local restrictions against those pinned ratios; `k5_q19_marked_seven_witnesses.py <prior seed manifest> <494-label manifest> --emit-rhs` independently checks and emits the exact seven witness RHS.
