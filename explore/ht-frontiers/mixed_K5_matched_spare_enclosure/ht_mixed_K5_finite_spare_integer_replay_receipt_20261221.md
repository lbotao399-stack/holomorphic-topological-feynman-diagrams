# Independent integer-only verification of the finite spare tail

Same physical fixed mixed K5 at 2244343341 and actual complete-positive
spare-height rim (also pure mode0) as in
ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md,
SHA 431a152d183cc6cf11560141c3e4c99cc435ee2ac9cd2720b0173c4b2050e0d2.

Run:
  python3 ht_mixed_K5_finite_spare_integer_replay_20261221.py
SHA-256 375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400.

No floating-point arithmetic at all: fixed scale 10^36 exact integer
endpoints, floor/ceil directed products and reciprocals, integer roots,
and positive series remainders for log and exponential. Inputs are
the two previously discovered finite split settings, not searched.
Standard library only. Cold EXIT0 in about 0.064 s:
  h=1/1000: [0.000562323477239601,0.000909795858593996]
  h=1/2000: [0.000288553931888139,0.000385870014532082]
These independently reproduce and slightly tighten the C++ bounds.
No full-period enclosure is altered without a corresponding positive
compact complement. Neither input nor output is an asymptotic estimate.
