# Cold refined low-mode compact correction and improved actual fixed upper

Canonical real fixed mixed K5 at 2244343341. With the independently
verified sparse mode0 lower additions, the direct actual bracket is
[
  19.79026094590387 < P+Q < 20.124385345023738.
]
No result from a deformed tube, no asymptotic tail evaluation, and
no subtraction of a rounded physical envelope is used.

## Cold archive correction

Source ht_mixed_K5_archive_exact_spare_low_modes_correction_20261221.cpp,
SHA 6d16c2e8dea6afe08972c36a8b5e608663392db8edab9c425aeffcd45a907577.
Full domain/mode cover, exact compiler/arguments and kernel proof:
ht_mixed_K5_archive_exact_spare_low_modes_correction_cover_20261221.md,
SHA dd8de80d909973ae8f1e9ae7729a19fe9bb6887f927ae4be20c5277c257c5139.
Cold EXIT0, 123.609s, shared Fermi 15120 sign rectangles, CRT
maximum rows (278811,746363), (156831,466586), (244792,676953).
Three directed archive correction findings on the same arrays:
  modes1..1 upper 0.02376582105324895
  modes1..2 upper 0.027521385661266259
  modes1..3 upper 0.028599914056189495
Only the third wins with the stronger global high-mode envelope below.
The previous aggregate L² tail alone was a little too loose.

## Resolve individual modes before applying the L² tail estimate

Let H_j denote the physical Finner/L² bound from the existing proof
without its terminal angular factor 1/(2j+1); thus it bounds
exactly the shape kernel with n^j outside the moving weight.
Individual mode j is bounded by (H_j J_j(0)), since the
beta-integral defining (J_j(m)) decreases in m. Use
[
 J_j(0)=\frac\pi4\frac{\operatorname{Cat}(j)}{4^j}
]
by the elementary beta moment. For a tail starting at N sum these
independent ceilings through j=47 and use the existing whole-tail
bound (H_{48}/97) exactly once for j>=48. There is no estimate
of the uncomputed remainder from a fitted decay pattern.
This resolves the cheap angular coefficients that the previous
coarser terminal J-tail bound did not distinguish.

Exact rational and integer-square-root replay:
ht_mixed_K5_higher_spectral_Finner_mode_resolved_tail_20261221.py,
SHA a01c7374fbcdf55b4047a75a85c1b589971ebc65931c1f39cffdf9338a4afa1d.
Run python3 SOURCE, no argv. Directed global ceilings:
  modes>=2 .009931805108181
  modes>=3 .002370959006807
  modes>=4 .000861444198764
The geometric factors and exact site L² norms are from
ht_mixed_K5_higher_spectral_Finner_L2_tail_proof_20261221.md,
SHA 32e2a4888c534b79e4429ecba889349c9370ac2e7749cb8916214c79c197959d.

## Exact positive whole sum, no duplicated physical modes

   1.23926978416218       unchanged restricted archive mode0
    .02859991405618950    new restricted archive modes1..3
    .036867173661350      direct old9 ceiling for requested modes0..3
    .02940040403935940    prior nine direct mode0
    .03388437320351078    supplemental twelve direct mode0
    .00302209298225       retained rim ceiling for requested modes0..3
    .000385870014534      spare terminal ceiling for requested modes0..3
    .000861444198764      whole physical modes>=4
  18.75209428870560       original analytic base
  -------------------
  20.12438534502373768

The actual modes0..3 and modes>=4 cover is disjoint. Positive
inherited ceilings on direct and rim shapes may include unused
higher-mode mass as conservative slack, but the physical
quantities assigned to those pieces do not double count modes>=4.
The actual lower given above is independently staged in
ht_mixed_K5_mode0_B52_sparse_lower_scout_receipt_20261221.md,
SHA f21bc892760ca06cc63345625fa03a822541ef2cd9ed6489c6f52cbad9980e3c.
