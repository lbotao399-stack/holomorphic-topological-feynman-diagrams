# Complete actual real root atlas along the physical fixed-q line

Fix q=162/215 and use z=1/b, t=q/(1+z−q), giving the physical z interval (109/215,1). Combining the audited closed interval packets gives the following actual real-root count throughout the whole physical interval (109/215,1). The last literal endpoint packet proves all phases on .915≤z<1 directly, without invoking an unquantified near-endpoint cutoff.

Thresholds in exact order:
- a∈(.528,.529): first C=0 (upper constant-crossing curve);
- o_1∈(.572553,.572555): first simple crossing through ξ=0;
- f∈(.79713,.79714): ordinary older minimum fold;
- d∈(.8112,.8113): second C=0 (lower constant-crossing curve);
- o_2∈(.84618,.84619): second simple crossing through ξ=0.

| Physical fixed-q pins | Actual simple negative roots | Actual simple positive roots | Exceptional roots |
|---|---:|---:|---|
| z≤a | 0 | 0 | no finite root at a |
| a<z<o_1 | 1 | 0 | |
| z=o_1 | 0 | 0 | one simple root at ξ=0 |
| o_1<z<f | 0 | 1 | |
| z=f | 0 | 1 | one double negative root |
| f<z<d | 2 | 1 | |
| d≤z<o_2 | 1 | 1 | |
| z=o_2 | 0 | 1 | one simple root at ξ=0 |
| o_2<z<1 | 0 | 2 | |

The early segment is checked directly by `FIXED_Q_EARLY_DIRECT_ALL_PHASES_CENSUS.md` on z_min<z≤5/7, including pins approaching the excluded t=1 endpoint. This uses a fixed-line monotone-density certificate and literal moment signs, not any broad b-ratio phase census or near-sharp predecessor. Its two parameter thresholds come from the independent global fixed-q finite-part and origin certificates. The actual ordinary fold is independently enclosed and matches the named older middle minimum when its exact coordinate rectangle maps into the existing unique old-fold chart; that name identification is not a root-count prerequisite.

For z≥5/7 the complete chain of literal closed interval packets is:
1. `FIXED_Q_BEFORE_FOLD_GAP_ACTUAL_REAL_CENSUS.md`: [5/7,.79], one simple positive root.
2. `MIXED_SIGN_DENSITY_TWO_PARAMETER_FOLD_CENSUS.md` or the scalar fixed-q full census: [.79,.805], exact zero/ordinary minimum/two negative roots, one positive.
3. `FIXED_Q_LOWER_ESCAPE_ACTUAL_REAL_CENSUS.md`: [.805,.812], exact loss of the far negative root at d without a finite multiplicity event.
4. `FIXED_Q_ORIGIN_CROSSING_ACTUAL_REAL_CENSUS.md`: [.812,.855], one always positive root, second crosses the origin at o_2.
5. `FIXED_Q_TWO_POSITIVE_MIDDLE_ACTUAL_REAL_CENSUS.md`: [.855,.915], exactly two simple positive roots.
6. `FIXED_Q_TERMINAL_ALL_PHASES_CENSUS.md`: [.915,1), exactly two simple positive roots and no finite gap to the excluded endpoint.

All neighboring cuts are included by both adjoining chart proofs. Their actual count labels, threshold order and physical pin containment are independently checked by `verify_fixed_q_full_atlas_overlap_joins.py`. This linkage uses no all-pin phase census outside the fixed-q line. The only general antecedents are the corrected source/density identity, the global at-most-two density derivative bound where explicitly used, and the established proper physical real tails.

All direct physical intervals, the separated terminal limit, and the three direct early-source scripts passed the fresh independent source replays. The overlap checker verified every seam. The [exact physical finite-part normalization](PHYSICAL_FINITE_PART_EXACT_POSITIVE_PREFACTOR.md), not only its sign-reduced polynomial, has independently been reconstructed. This atlas concerns only the stated fixed q line and the real source axis.
