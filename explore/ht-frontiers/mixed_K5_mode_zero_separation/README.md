# Exact mode-zero representations and the sharp positive truncation rate

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


The canonical fixed mixed K5 pair kernels share an exact spherical Riesz basis and have a nonnegative Gaussian-feature representation. Asymmetric placement of site weights gives true global Hilbert–Schmidt pair operators; the symmetric placement fails. More sharply, for the actual positive Neumann pair-degree truncation the physical mode-zero error is `C_*/K + o(1/K)` with `2.1205334554786718 ≤ C_* ≤ 2.1206236039553681`. The leading contribution is from two shared ideal anchors. See the [asymptotic proof](ht_mixed_K5_mode0_positive_truncation_sharp_global_coefficient_20261221.md) and [integer/rational replay](ht_mixed_K5_mode0_positive_truncation_leading_replay_20261221.py).

This is a sharp result for this approximation only, not a finite-degree enclosure or a complexity lower bound for alternative weighted quadratures.
