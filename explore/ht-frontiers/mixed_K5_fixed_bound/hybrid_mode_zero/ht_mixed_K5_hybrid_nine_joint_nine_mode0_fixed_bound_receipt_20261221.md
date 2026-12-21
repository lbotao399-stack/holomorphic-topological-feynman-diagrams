# Actual fixed P+Q: nine joint replacements plus nine disjoint pure mode-0 replacements

Canonical label 2244343341. No complex tube result enters.
Certified strict bracket:
\[
 19.79023975125931 < P+Q < 20.177390502557.
\]

## Independently positive upper addends (no subtraction of ceilings)

* **Remaining mode 0:** printed 1.31528671855939, outward ceiling
  1.31528671855941. Its compact archive mask skips old9 AND new9.
* **Remaining modes >=1:** printed .0407198246085805, outward
  ceiling .040719824608582. This compact archive mask skips ONLY
  old9, so higher terms on every new9 block are still included.
* **Old nine joint blocks:** .036867173661350, sum of separate direct
  all-mode outward ceilings. Indexed as x and y both having radial
  macro-start 48 or 64 with archived offsets 0..31 and 992..1023,
  plus i=j=48 and offsets 32..63. Receipts:
  ht_mixed_K5_nine_shared_Fermi_block_competitors_20261221.md
  SHA-256 204fa3ff88576d0798c166dd4cbf8bd4de63130948e2e84eab7a8ca41a95d448.
* **New nine pure mode-0 blocks:** .02940040403935940. Indexed by
  kept radial starts (80,80),(80,64),(64,80) each with archived
  x−y offsets 0..31 and 992..1023, plus (64,64) offsets 32..63 and
  960..991 and (48,48) offsets 960..991. Direct y−x starting offsets
  for these four types are, respectively, -31, 1, -63 and 33.
  Source, commands, cold selected pure archived charges and each
  competing direct upper are given in
  ht_mixed_K5_new_nine_pure_mode0_block_receipt_20261221.md
  SHA-256 11d78d6500e3c53ddfece9b43c502caa605f96b6683581b66088d7c5dd3e0c84.
* **Complete retained-pair exterior rim:** .00302209298225, from
  the verified unchanged two-Poisson biheight rim replay.
* **Independent analytic base:** 18.75209428870560.

Their exact rational decimal sum is 20.17739050255655140.
This is a .001439520676 improvement of the previous full
nine-joint-block upper 20.178830023233. The higher-mode correction
on the new nine blocks is not removed, reweighted, or inferred
from any rounded difference. Both replacement masks are checked
disjoint at runtime.

Cold complement exact source:
ht_mixed_K5_quartic_compact_except_nine_joint_nine_mode0_20261221.cpp
SHA-256 2959fc1910f4a730d0627d69c06b859a7a3489c54d96bbdad4343d344aaa8500.
Compile with g++ -O3 -std=c++17 -fno-fast-math and run with no args.
EXIT0 in 159.195 seconds wall. Six directed CRT checks:
main (554486,1533033), (648399,1693804), (444059,1314019);
correction (283152,763359), (213638,786184), (293555,905991).
The binary's printed raw compact total 1.35600654316797 contains
only untouched contributions; do not use its legacy printed rim
or printed complete-looking number.

The unchanged lower 19.79023975125931 directly combines a cold
B52/J12 pure-mode0 lower and independently cold verified positive
higher-mode credits, with exact rational arithmetic:
ht_mixed_K5_mode_zero_B52_combined_lower_receipt_20261221.md,
SHA-256 3376054ac28a4c52740be5aa1b6bfafc09b951d48974ad2de2c7f44c53e89c0e.
Nothing about the finite constant or analytic structure of a
complex deformation is inferred from this real fixed-period bound.

The full direct competitor batch and the separate mode-dependent complement both passed independent cold replay. The [nine joint block certificates](../nine_block_B40/) and [B52 positive modal lower](../mode_zero_B52/) are unchanged dependencies.
