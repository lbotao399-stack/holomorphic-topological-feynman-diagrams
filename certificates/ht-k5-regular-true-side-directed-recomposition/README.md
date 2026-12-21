# Whole physical K5 regular contrast: sharpened sign enclosure

In the mixed regular comparison (not the direct ordering of the original K5 periods),

    -0.125159 < R_E - R_A < 0.013849.

The lower bound uses the [whole physical mode-zero deficit](ht_mixed_K5_EA_k0_native_deficit_bound.md); the upper uses the [direct signed mode-one enclosure and finite recomposition](ht_mixed_K5_EA_whole_k1_refined_Haar_sides.md), with the true-side [mode-two enclosure](ht_mixed_K5_EA_whole_k2_Haar_side_cubature.md). All complete physical mode supports and the unchanged higher-mode remainder are included. The full contrast still has undetermined sign.

Replay with Python standard library:

    python3 ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py
    python3 ht_mixed_K5_EA_k0_native_deficit_bound.py

These recalculate the new directed rational bounds and recompose inherited lower-mode inputs and the retained tail envelope. They do not rerun the prior physical integrations underlying those input bounds. Exact arithmetic decides the inequalities; the displayed decimal transcripts are diagnostics only.
