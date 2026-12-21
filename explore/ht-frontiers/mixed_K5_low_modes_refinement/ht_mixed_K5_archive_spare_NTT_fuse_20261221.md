# Exact fused mode-zero CRT after certified spare subdivision

Canonical fixed physical K5 mixed scalar 2244343341, restricted
N352 compact mode0. The separately cold verified four-strata
endpoint is unchanged by this **unrun whole-archive optimizer**.
This package proves exact integer fusion and passes a finite
independent integer fixture; it does not claim measured
whole-archive speed or improved period.

For every stratum s, retained radial pair i,j, and cyclic
angular bin k, let x_s,y_s be the nonnegative integer original
ceil rows. The standard circulant cross-correlation is
 C_s(k)=Σ_a x_s(a+k)y_s(a).
Both exact NTT moduli P1=998244353, P2=1004535809, and old
frequency reversal b[-m] are inherited unchanged. By linearity,
 form ∑_s Xhat_s(m) Yhat_s(−m) mod P_l first, then apply
 a **single** inverse transform on each modulus. This returns
exact lifted integer Σ_s C_s(k), provided the verified global
no-wrap condition
 Σ_s max_i Σ_a x_s(i,a) · max_j Σ_b y_s(j,b) < P1 P2
holds. It bounds each particular k by positivity. Use 128-bit
summation for this guard, and require each recovered C not to
exceed it. Working modular accumulation up to four terms fits
safely in 64 bits. The guard may reject a table even if every
true individual angular C were smaller; do not bypass it.

All spuriously overlapping retained macro masks, geometry
weights K(i,j,k) and angular splitting coefficients are
identical across mode-zero spare labels, so multiplying the
positive sum by the original K and original lip prefactor
is legal after exact aggregation. Each individual site
supplier is still rounded upward with the original per-row
ceil; perform no extra re-averaging across labels. Subsequent
float accumulation order changes relative to the 4 separate
positive directed totals; exact convolutions agree but final
upper endpoints need not match bitwise. A future cold can
compare both bounds without assuming one is smaller.

Generators and sources:
- Pinned unfolded source ht_mixed_K5_archive_spare_negative_split_mode0_20261221.cpp
  SHA 42cf8189466d8903a925eef65f6021d8629df8a588e9b4c6d5cf92a283568f7d.
- Fused generator ht_mixed_K5_archive_spare_NTT_fuse_generate_20261221.py
  SHA eb740a00a0b2fc52eff6a1e8ff829912f369326b35d95f2a11612c3027f28254;
  generated C++ SHA df894ee080bf27b451ccb741538ea310ab61dd0ba0b0fe1bb1ccf3411783beb3.
  Syntax check under g++ -fsyntax-only -O3 -std=c++17 -fno-fast-math
  PASS. It is not launched on whole N352 here.
- Small exact fixture generator
  ht_mixed_K5_archive_spare_NTT_fuse_fixture_generate_20261221.py,
  SHA 2fba49aad74c4e72c5a24dc3ed029fbd4c561b86dc7cb09a24540df63eaf41ec.
  Generate a temporary check.cpp beside or with absolute output path,
  SHA a53169eeb9f5a100859722e2fe541b6315636ce04ec16acc907fbb10e22358d3,
  compile g++ -O3 -std=c++17 -fno-fast-math; standard random
  seed 20261221 selects six sparse integer fixtures.
  EXIT0, exact manual direct cross-correlation vs each of four
  separate CRT lanes and vs the fused total on every one of 6×1024
  angular outputs. All matched exactly.

Fusing saves inverse work but additional four transforms per
site per spare label are unchanged, and positive Fermi moment
table creation remains substantial. Fused memory increases by
the copied forward arrays (approx 23 MiB for four labels).
Do not report whole runtime or a fresh period bound until actual
fused execution with the inherited exact mask and guards.
