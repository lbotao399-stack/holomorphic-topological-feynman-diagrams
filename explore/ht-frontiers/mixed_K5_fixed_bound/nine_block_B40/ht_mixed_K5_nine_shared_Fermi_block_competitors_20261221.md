# Nine disjoint genuine shared-Fermi competitors for the fixed-period upper

Canonical input 2244343341; no deformed tube. The proof and scopes of
the actual shared-spare positive bounds are exactly those of
ht_mixed_K5_dominant_pair_shared_Fermi_replacement_proof_20261221.md.
The published base/rim/compact archive and lower checker are
byte-identical to the local sources (see final section).

For the last six rows a directed joint-J lookup accelerates replay.
On a 4096 dyadic grid round the optimal rectangle moduli n up and m down.
At its two indices use upward \(aP_0(m)+n c(n)P_1(m)\) and the
appropriate one-modulus cap, choosing their positive minimum.
These remain upper bounds by monotonicity of each positive factor.
The powers and intervals are the same as in the prior exact formula.
The first block's lookup result .004488419134023564 is only
.0000002440358769602 above the non-table block bound, and runtime
23.057s instead of about 54.9s. The best non-table result is retained
for the first three blocks. The lookup is a separate source:
ht_mixed_K5_dominant_pair_shared_Fermi_jointJ_lookup_replay_20261221.cpp,
SHA-256 9255375e5ed96e59e9e49cb1996138c2146bb3d8dc7770e031751f41cc56105f.
The precise non-table source is the separately staged and cold-replayed
ht_mixed_K5_dominant_pair_shared_Fermi_jointJ_replay_20261221.cpp,
SHA-256 511e6ef51cad8aabc4f0474615f73d306a6195506d54d460c9462e815336c018.
Compile as g++ -O3 -std=c++17 -fno-fast-math. Each run uses its three
direct indices followed by 4 128 64 64.

| Kept radial start i,j | archived x-index minus y-index | direct k start | archived charge, printed | outward direct upper |
|:--|:--|--:|--:|--:|
|64,64|0..31|-31|.0048082691521090177|.004488175098147|
|64,64|992..1023|1|.0047280479316238406|.004483937770262|
|48,48|0..31|-31|.0048018127467295973|.004402054713950|
|48,48|992..1023|1|.0047391917983632924|.004405783780120|
|64,48|0..31|-31|.0041202832313879433|.003908233129759|
|48,64|0..31|-31|.0041075603576583748|.003829625337744|
|48,64|992..1023|1|.0040705510659321915|.003829746326006|
|64,48|992..1023|1|.0040660223563549454|.003926134076120|
|48,48|32..63|-63|.0038677855570679346|.003593483429242|

All direct competitors EXIT0, each includes both the complete
genuine interior shared-spare contribution and its own analytic
spare exterior. The 9 direct outward charges sum to .036867173661350.
The reported old charges sum .0393095241972271376 (diagnostic only;
a new full-period upper needs the separate untouched compact sum,
not subtraction of these rounded charges).

## Read-only publication identity check

On branch research/ht-kernel-frontiers-20261220, draft PR #3,
all of these published sources under
explore/ht-frontiers/mixed_K5_fixed_bound/
have remote Git blob hashes exactly equal to git hash-object of
the corresponding local archived bytes:
* ht_mixed_K5_direct_biheight_twopoisson_rim_replay_20261221.cpp:
  dc1e677d6d0d848dd1cc50760b1a81b6abbe9c78.
* ht_mixed_K5_undamped_analytic_base_exact_check_20261221.py:
  68c93198005585c80e7d63d5b0d37480ef17f396.
* ht_mixed_K5_undamped_elliptic_split_mquartic_three_replay_20261221.cpp:
  19061b0eddf305bcd6a6ace77c08bfc2e3c6c37e.
* ht_mixed_K5_spectral_directional_variance_lower_v2_replay_20261221.cjs:
  2769b89571ad9f60cd0d246ac622c5b20aa67ffb.

