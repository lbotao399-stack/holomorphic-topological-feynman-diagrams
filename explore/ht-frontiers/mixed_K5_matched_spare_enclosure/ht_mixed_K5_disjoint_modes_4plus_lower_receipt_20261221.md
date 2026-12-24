# Independent additional positive spectral lower, actual fixed mixed K5

Canonical real fixed J, Schwinger string 2244343341. Mode indices 4–7
are additively disjoint from the earlier direct mode0 B52 and
modes1–3 B40 coefficients. No spatial spare lower is added; no
iterated overlap ambiguity. One analytic base is included only
after summing all directed coefficient lower bounds.

New source ht_mixed_K5_disjoint_modes_4plus_lower_20261221.cjs
SHA 6f03e89deae3c8dc1f33bca5fd10fda144bf99c589fbc1838c38b6bcc4e25c29.
It is the previously verified positive variance lower code with
the output/the two beta and contraction loops restricted to
indices n>=4, exact beta-table rows stored at their actual index,
and small argument caps. All validated physical factors are unchanged.
Use existing helper ht_mixed_K5_positive_vectorized_triple_dot_20261221.cpp,
g++ -O3 -march=native -std=c++17 -fno-fast-math. Then with writable
temporary directory:
  K5_DOT_HELPER="$PWD/dot_helper" node ht_mixed_K5_disjoint_modes_4plus_lower_20261221.cjs 16 8 8
Cold EXIT0 12.747s, 16384 microcells/site. Output coefficients:
  [1.0070085438959971e-8,2.1319057189047226e-9,5.207458884766143e-10,1.4137313781879044e-10]
Use individually directed lower values
  [1.0070085438959970e-8,2.1319057189047225e-9,5.207458884766142e-10,1.4137313781879043e-10].

For modes0–3 use the separately verified directed decimals
[.0007185955056620092,.000008827738088640726,.0000007285477286824574,
 .00000011991151822793144].
Apply the exact same finite normalization
(4\sqrt\pi(1+\pi²/6)+256\pi\sqrt\pi\sum c_n)
with rational lower pi, integer-sqrt lower, and an outward
decimal lower. This yields strict physical
  P+Q >19.79025808894505.
Previous lower was 19.79023975125931. Combined with independently
verified matched spare complement, the new upper is 20.124502776481.
