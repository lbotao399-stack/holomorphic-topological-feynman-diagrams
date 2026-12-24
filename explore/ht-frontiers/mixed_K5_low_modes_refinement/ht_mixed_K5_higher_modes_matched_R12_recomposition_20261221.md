# Exact ownership splice of the public full k>=4 K5 higher-mode charge

Canonical fixed real mixed K5 2244343341, same public sixteen-strata
main compact modezero and four accepted direct refinements. Replace
only the independently owned whole-domain physical modes k>=4 bound.
No change to lower, analytic base, k0..3 compact/direct/rim/terminal
coefficients, or any masks, deformation or source family.

## Public immutable inputs and physical ownership

Read PR #3 branch research/ht-kernel-frontiers-20261220,
directory explore/ht-frontiers/mixed_K5_low_modes_refinement/.
These exact paths are verified by read-only GitHub connector;
the following Git object SHAs pin their contents.

- ht_mixed_K5_archive_exact_spare_low_modes_final_receipt_20261221.md
  Git blob 6e47a3d0b1a06bf07bf84c74bcf64f4afba77301:
  actual .000861444198764 owns *whole* physical k>=4; direct old9,
  retained rim and spare terminal are assigned to k0..3 and do
  not double count physical higher modes (their positive ceilings
  may contain unused slack).
- ht_mixed_K5_higher_spectral_Finner_mode_resolved_tail_20261221.py
  Git blob 26715ea1739e050af9aa3a3950276206e74569f6, byte SHA256
  a01c7374fbcdf55b4047a75a85c1b589971ebc65931c1f39cffdf9338a4afa1d.
  The exact arithmetic forms separate global mode ceilings
  for each k=4,...,47, plus one global Finner tail k>=48.
- ht_mixed_K5_archive_spare_NTT_theta16_cold_20261221.md,
  Git blob 6cb2b8f5f50b2c9ca6c6de967c3304ae747c41ae:
  exact old outward sum 20.076951383094440247.
- ht_mixed_K5_archive_spare_negative_split_mode0_recompose_20261221.py,
  Git blob e597cc804b2092becffc692b2a8211a7384450b4:
  old k0..3 and analytic addends, with ownership in accompanying proof.
  It includes .000861444198764 as one independent additive ceiling.

## Exact isolated higher-mode replay

Use the same pinned Finner arithmetic, with no change to individual
mode estimates. Let F_k=upper(k)(2k+1)coeff(k) in its script; all
these are exact rational ceilings for whole physical mode k.
Outward individual 21-decimal diagnostics (the actual arithmetic
sums the unrounded Fractions) are:

  k=4   .000468290761513874516
  k=5   .000185965245114080848
  k=6   .000086625610138771031
  k=7   .000045135506228185661
  k=8   .000025556438529235728
  k=9   .000015430206167215021
  k=10  .000009804944914191544
  k=11  .000006495590217176762

Their exact rational sum is <.000843304302822732. Then use one exact
canonical global tail k>=12 bound R12≤C_* /(12−19/4)^5, with
rigorous limiting coefficient C_*≤.165429027154304664; thus
R12<.000008258890021520. The positive sum on k=4,...,11 and on k>=12
is the new whole physical k>=4 cover. No separately charged k4..11
is skipped, and we never remove a rounded estimated k>=12 part
from an aggregate bound. The arithmetic uses exact rational F_k
and R12, then rounds the new whole addend once:
      complete physical k>=4 upper .000851563192844252.
The old pinned .000861444198764 is independently recomputed by
the checker, as is its isolated old Finner k>=12 cap
.000018139895941 (for comparison only).

## Cold replay order and exact recomposition

Alongside the above pinned Finner script, use:
1. ht_mixed_K5_higher_modes_exact_tail_constant_20261221.md and
   ht_mixed_K5_higher_modes_exact_tail_constant_20261221.py;
   proof SHA e0fe21a5500be906aac676cc580cc3c223e03fb9e7599f1d4c9a9d6f331278ca,
   code SHA 912b532848f8667515d17c6edb1eb893383b97672561f3b2e575ad6b7deae45a.
   Run python3 [code] 128; limiting coefficient interval above.
2. ht_mixed_K5_higher_modes_finite_tail_from_exact_constant_20261221.md
   and ht_mixed_K5_higher_modes_finite_tail_from_exact_constant_20261221.py,
   proof SHA 6f55adf382208059d80c4ebf5745fa70b7ef8a57caffdb096e7d371e27ff417a,
   code SHA bb132a9370f9d58cf3315cb9fa6a72000f74cb62b3c06405615978ca8c289f0f.
   Run python3 [code] 12. This uses actual finite comparison, not
   insertion of an uncontrolled limiting coefficient.
3. python3 ht_mixed_K5_higher_modes_matched_R12_recomposition_20261221.py,
   SHA 691c4c4fa5a97e68b965924b709c2e7e71b76bcb2d707fc29bb9ef21fd62ddab.
   It also independently checks the old aggregate and both scopes.

Current four-direct public variant with same 16-strata main:
   1.19222125016237 + .02859991405618950 + .03388437320351078
 + .00302209298225 + .000117568017020512 + .036842695096826677
 + .029307756671908778 + 18.75209428870560 + .000851563192844252
 = 20.076941502088520499 exact outward sum, strictly displayed as
          P+Q < 20.076941502088520500.
Reduction of the one rounded independent addend .000009881005919748.
Old direct-block variant with the same public terminal cap:
   exact outward sum 20.077058628020494444,
   strict P+Q <20.077058628020494445.
No lower result is revised. These are exact-scope directed archive
replacements, not evaluations of the true fixed P+Q or a statement
about an arbitrary diagram. All three bundled replay steps are
standard-library exact rational arithmetic.
