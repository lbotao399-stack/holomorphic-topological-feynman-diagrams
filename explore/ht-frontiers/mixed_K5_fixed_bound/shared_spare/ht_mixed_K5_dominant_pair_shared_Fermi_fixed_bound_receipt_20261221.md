# Certified actual fixed-period endpoint after replacing one dominant block

Canonical label 2244343341. No deformed-tube calculations enter.
Shared-spare proof: ht_mixed_K5_dominant_pair_shared_Fermi_replacement_proof_20261221.md
(SHA-256 1977331694b5857048b23bdf95d8dd0d7bcb54a07008eda144ba1c5a6ca596fb).

The separately verified unchanged compact complement omits exactly
archived i,j=64..79 and k=0..31, with all row-mass checks intact.
Cold EXIT0: main 1.37778257926306, correction .043565143677317,
untouched compact total 1.42134772294038. Use the outward ceiling
1.42134772294040. Source ht_mixed_K5_quartic_compact_except_dominant_replay_20261221.cpp
SHA-256 7505bbbf117fda4a7c6a3dc94f452551953f41d3019498fc8f055d5ddbc66f63.
Compile with g++ -O3 -std=c++17 -fno-fast-math; no arguments.
Its printed rim is the older weak one, not used.

The shared-Fermi joint-J competitor in that same block is cold
EXIT0 in 54.918 seconds. Arguments are 64 64 -31 4 128 64 64,
with relative offset convention opposite to the archive.
Spare cells: 18496. Interior upper .0044794495724113786,
spare exterior .0000087255257352166732, total .0044881750981466033.
Use outward ceiling .004488175098147.
Source ht_mixed_K5_dominant_pair_shared_Fermi_jointJ_replay_20261221.cpp
SHA-256 511e6ef51cad8aabc4f0474615f73d306a6195506d54d460c9462e815336c018.
Compile with the same flags. The exact separate dyadic-tail replay
without joint J gave .0047358267575298438 and confirms usefulness of
the shared-spare approach; the archived old block charge was
.0048082691521090177.

Use previously reproducible directed whole retained-pair rim
.00302209298225 and analytic base 18.75209428870560.
The exact sum of four ceilings is
1.42134772294040 + .004488175098147 + .00302209298225
+ 18.75209428870560 = 20.180952279726397.
The unchanged directed lower is 19.78095335052637.
Hence

    19.78095335052637 < P+Q < 20.180952279727.

The net improvement of .000320094054 is small numerically but the
first verified complete-block switch to actual shared-spare directed
quadrature. There is no subtraction of unrelated upper bounds, no
extrapolation, and no claim of numerical evaluation of the whole P+Q.

The analytic base, directed lower, and improved two-height rim are the unchanged components of [the prior certified enclosure](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/5c38ced2169474309e0b3cd634d5a49400b9ed91). Independent recompilation reproduced both replacement and untouched compact bounds.
