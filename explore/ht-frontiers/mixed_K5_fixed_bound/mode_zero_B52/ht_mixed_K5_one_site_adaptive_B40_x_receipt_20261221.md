# Fixed P+Q lower after retained-x selective refinement

Same canonical real positive 2244343341 period; no deformed tube.
Use the previously staged one-site adaptive Node replay and
rectangular positive directed helper; proof and exact source hashes
in ht_mixed_K5_one_site_adaptive_lower_pilot_proof_20261221.md
(SHA-256 3998cb6804db96e4fe6f2aee8dfe0d7daec966f9a1d5e093f0a9ada566b888fb).
Compile with g++ -O3 -std=c++17 -march=native -fno-fast-math.
Set K5_DOT_HELPER to the absolute helper binary path. Invoke Node
with args 40 12 4 400 0.

Cold EXIT0 in 215516 ms: unchanged 230400 directed microcells
per site, leaves (2800,1600,1600). Refine the 400 ranked x
parents only. Four positive directed mode receipts:
.0007170836665760083,
.000008827738088640727,
7.285477286824575e-7,
1.1991151822793145e-7.
Total .0007267598639115569, printed lower 19.78808463678642.
Use strict outward lower 19.78808463678641. This improves the
uniform B40 lower by .00180374988311 and the smaller adaptive
spare-only replay by .00117496789764. Choice of x was based on
the separately tested coarse equal-budget pilot; the fine endpoint
still uses only its own fully directed calculation.
The upper stays unchanged at 20.178830023233.
