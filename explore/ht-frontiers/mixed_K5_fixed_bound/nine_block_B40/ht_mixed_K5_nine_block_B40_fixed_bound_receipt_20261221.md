# Actual fixed mixed K5 enclosure: nine direct blocks and finer directed lower

Canonical Schwinger label 2244343341. Cold verified complete enclosure:
    19.78628088690330 < P+Q < 20.178830023233.
No complex deformed-tube result enters.

Lower: 40/12/4 v2 directed positive spectral bound, with separately
verified binary64 vector helper. Printed 19.786280886903306; strict
outward lower stated above. Proof and run instructions
ht_mixed_K5_vectorized_positive_lower_40_12_4_proof_20261221.md,
SHA-256 6fd6eb7e1a71c52abd9f51ece970cd63f64e2a57c3fc70baead50a94b962d540.

Upper: direct positive retained-pair block competitors enumerated
with their nine individual outward ceilings, disjoint identities,
source replays, and public base/rim identities in
ht_mixed_K5_nine_shared_Fermi_block_competitors_20261221.md,
SHA-256 204fa3ff88576d0798c166dd4cbf8bd4de63130948e2e84eab7a8ca41a95d448.
The upper charges sum exactly .036867173661350.
In the untouched compact replay, omit precisely all offsets
0..31 and 992..1023 for i,j both in 48..79, plus offsets 32..63
when i,j both in 48..63. This is all and only the nine certified
disjoint replacement blocks. The rest of the old positive
contraction is recomputed directly (no subtraction). Cold EXIT0
printed main 1.34612664327485, correction .0407198246085805,
compact 1.38684646788343, outward ceiling 1.38684646788346.
All six CRT row sum pairs match the archived quartic replay.
Source ht_mixed_K5_quartic_compact_except_nine_blocks_replay_20261221.cpp,
SHA-256 ef2852a63a9498992463c4e1b080265ec6f53c7f8c22d8e0f80959b35ea4403a,
compile g++ -O3 -std=c++17 -fno-fast-math, no run arguments.
Do not use the weaker rim printed by the compact binary.

Exact sum of positive padded ceilings:
1.38684646788346 + .036867173661350 + .00302209298225
+ 18.75209428870560 = 20.17883002323266.
The first two terms cover the compact domain by exact disjoint
positive bookkeeping. The third is the independently verified
entire exterior retained-pair rim, and the fourth is the analytic
additive base. The unchanged base/rim sources already exist as
byte-identical replay files in draft PR #3, with verified remote
blob hashes in the nine-competitor note. This is a strict interval
for the actual fixed, undamped positive period, not a value claim.

Independent full replays reproduced B40/J12/four-mode lower 19.786280886903306, all nine replacement ceilings, the recertified compact complement, and the exact addition of positive upper charges. The [non-lookup shared-spare proof and replay](../shared_spare/) remain the fixed reference for the first three blocks. The [earlier base, lower and rim packet](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/5c38ced2169474309e0b3cd634d5a49400b9ed91) remains available.
