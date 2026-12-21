# Four matched positive replacements on the public fixed K5 upper

Canonical fixed real Schwinger scalar 2244343341, ordinary xy/xu
and half yu. Replace precisely four direct positive upper charges on
the already verified public cover. No deformed-tube estimate,
new lower endpoint, or private subtotal.

## Public accepted dependencies

Paths below are relative to explore/ht-frontiers on the research branch.

- mixed_K5_fixed_bound/shared_spare/
  ht_mixed_K5_dominant_pair_shared_Fermi_replacement_proof_20261221.md:
  normalized Fermi coordinates, physical balance and cell masses,
  terminal spare bounds on each direct block, same-support conditional
  Busemann estimate, and exact quartic scalar J directions.
- mixed_K5_fixed_bound/nine_block_B40/
  ht_mixed_K5_nine_shared_Fermi_block_competitors_20261221.md:
  old nine full-angular block scopes and component decimals.
  Only the old (64,64), k-archive 0..31 charge changes.
- mixed_K5_fixed_bound/hybrid_mode_zero/
  ht_mixed_K5_new_nine_pure_mode0_block_receipt_20261221.md:
  nine earlier pure-mode0 scopes and positive baseline;
  three values change.
- mixed_K5_low_modes_refinement/
  ht_mixed_K5_archive_exact_spare_low_modes_correction_20261221.cpp
  (pin 6d16c2e8dea6afe08972c36a8b5e608663392db8edab9c425aeffcd45a907577)
  and ht_mixed_K5_archive_exact_spare_low_modes_final_receipt_20261221.md:
  retained/spare mask, untouched archive modes1–3, and whole positive
  modes>=4. For untouched restricted archive mode0 use accepted
  mixed_K5_matched_spare_enclosure/
  ht_mixed_K5_archive_exact_spare_complement_full_receipt_20261221.md.
- mixed_K5_mode0_twelve_more/
  ht_mixed_K5_twelve_more_normalized_mode0_full_receipt_20261221.md:
  all twelve supplemental pure mode0 direct positives unchanged.
- mixed_K5_low_modes_refinement/
  ht_mixed_K5_terminal_stratified_opp_fixed_upper_20261221.md
  and ht_mixed_K5_terminal_stratified_opp_replay_20261221.py:
  latest public terminal cap .000117568017020512 and exact
  positive composition 20.124117043026224192.
- mixed_K5_fixed_bound/
  ht_mixed_K5_direct_biheight_twopoisson_rim_proof_20261221.md
  and ht_mixed_K5_undamped_analytic_base_exact_check_20261221.py:
  unchanged exterior retained-pair rim and analytic base.

The checker pins the archive mask C++ and terminal replay bytes.
The unchanged ceilings listed in public receipts were checked directly
against the published numerical tables. Replaying this package needs
no new N=352 archive contraction.

## Exactly matched support and physical correlation caps

Retained radial macro starts \(i,j\) each cover 16 bins of the original
\(q_i=(63/64)^i\) grid. With fine absolute angular indices a,b
modulo 1024, archive offset is \(k=a-b\), direct d is \(b-a\).
A length-32 direct range beginning d0 maps exactly to sorted
\(-d\bmod1024\). The same fine Cartesian pairs are integrated;
128 coarser angular groups bound spare factors only.
K=4 divides a radial macro into four 4-bin pieces, preserving
all boundaries. The checker enumerates the fine pairs, not just
the modulo integer endpoints.

| Kind | radial starts | direct d-start | archive k-start | outward new cap |
|---|---:|---:|---:|---:|
| all-mode upper for assigned modes0–3 | (64,64) | −31 | 0 | .004463696533623677 |
| mode0 only | (48,48) | 33 | 960 | .003340164400589060 |
| mode0 only | (80,64) | −31 | 0 | .003304041382070273 |
| mode0 only | (80,64) | 1 | 992 | .003310548013181746 |

The two folded Fermi spare angle axes have 68 intervals each:
63 initial 32-step bins and dyadic intervals from 2016 to 2047
on the 8192 full-angle lattice. With four sign choices this is
18496 cells. The inherited same-block positive analytic tail covers
the final one-step strip in either angle. It is included in each
outward cap and is not replaced by the smaller archive terminal cap.
No continuous angle-width interpretation is substituted for actual
fine-bin Cartesian membership.

For one true spare cell write \(X=e^{-h_{xu}},Y=e^{-h_{yu}},
T=e^{-h_{xy}},Q=TX\) and \(r_j=\operatorname{sech}v_j,q_j=p_u/p_j\)
in the fixed Fermi chart. The exact positive transfers are
\[
 F_x=q_x X(r_u/r_x)^{1/4},\quad
 F_y=\sqrt{q_yY}(r_y/r_u)^{1/4},\quad
 F_x F_y=(q_xX)\sqrt{q_yY}(r_y/r_x)^{1/4}.
\]
The shared transverse factor cancels *before* bounding the
conditional product. The same original directed local tu_j
bounds \(q_j e^{-h_{ju}}\), not merely the uncoupled product;
its positive maximizer and cell bounds are inherited from the
accepted direct proof.

For \(J_k(m)=\int_0^1 t^{2k}\sqrt{(1-t^2)(1-mt^2)}dt\)
the exact product expansion is
\(\sqrt Y J(QY,Y^2)=\sum_{k\ge0}Q^kY^{k+1/2}J_k(Y^2)\).
It is increasing in Q at fixed Y and increasing in Y at fixed Q.
For the latter derivative, with m=Y², the factor after
\(t^{2k}\sqrt{1-t^2}\) in the derivative-sign integral is
\(\{(k+1/2)-(k+3/2)mt^2\}/\sqrt{1-mt^2}\).
It decreases pointwise in m, and its limiting weighted integral
at m=1 is zero: \((k+1/2)/(2k+1)-(k+3/2)/(2k+3)=0\).
Hence the sign at interior m follows before reaching the endpoint;
positive monotone convergence handles the summed series. For the
endpoint choice use \(Q_{\max}=\min(Y^{hi},T^{hi}X^{hi})\) by
the physical triangle inequality and the directed suppliers.

In the all-mode block use the pointwise minimum of:
(1) previous separated FxFy times the unchanged approved J upper;
(2) shared transverse cancellation product times that same J upper;
(3) directed \(\mathrm{tu}_x\sqrt{q_y^{hi}Y^{hi}}(r_y^{hi}/r_x^{lo})^{1/4}\)
times the approved J upper at \((Q_{\max}Y^{hi},(Y^{hi})^2)\).
The existing Jup with Y fixed to its upper endpoint implements (3)
with the physical Q clip. This bounds the true jointly monotone product
before evaluation of a scalar polynomial; the polynomial itself
need not satisfy the same derivative. The pure mode0 cases use
the corresponding three local bounds (scalar J0 at Y_lo for
independent upper, normalized damping-modulus product evaluated
at Y_hi for its correlated alternative). Their unchanged spare
mass is applied on the same cell prior to taking the positive sum.
All new matched nonzero terms pass normal dot range guards before
directed inflation. This method cannot be applied after separately
integrated Hölder marginals, and it was not.

## Exact positive whole reassembly and replay

Let O,P,E be the disjoint sets of old nine full-angular, prior nine
pure-mode0, and supplemental twelve pure-mode0 direct macromasks.
For kept retained A: at n=0 direct masks O,P,E cover their whole
spare support, and the other retained cells split between restricted
archive S and its terminal S-complement. At n=1–3, only O is direct,
with *all* the other cells (including P,E) split in S/S-complement.
At n=0–3 the exterior \(A^c\) uses the independent entire retained
rim. All higher modes n>=4 use the separate whole positive
spectral tail, counted once. Direct full-angular and rim caps can
include unused higher-mode slack but their target physical summands
are the specified mutually disjoint ones. Exactly one analytic base.

Our exact checker tests all 22×22×32 macros with both spare flags,
the four changed 32768-fine-pair angle sets and all radial
products; it verifies the folded last strips and exact positive
rational sums. New old9 total .036842695096826677 and new
pure9 total .029307756671908778. Other accepted pieces
\[
1.23926978416218+.02859991405618950+.03388437320351078+
.00302209298225+.000117568017020512+.000861444198764+
18.75209428870560
\]
give exact new sum \(20.123999917094250247<
20.123999917094251\). This decreases the previous exact public
20.124117043026224192 by .000117125931973945.
The arithmetic uses only positive addends, not a cancellation
between independent rounded aggregates.

Staged sources:
- ht_mixed_K5_dominant_pair_allmode_endpoint_active_20261221.cpp,
  SHA de436a4237797e87f21b7aa1a8ed081c33431315011447a110bce62bf766fd77.
  Compile g++ -O3 -std=c++17 -fno-fast-math; args 64 64 -31 4 128 64 64.
- ht_mixed_K5_mode0_shared_spare_correlated_active_block_20261221.cpp,
  SHA f49034f04525ac8bae69bf028f2eea772d9c063dc558be9cb4a2b53cbd6d6907.
  Same flags; commands 4 128 64 64 48 48 33; 4 128 64 64 80 64 -31;
  4 128 64 64 80 64 1.
- ht_mixed_K5_four_blocks_public_recompose_20261221.py,
  SHA cc855ad20ae56bbe0f269c2d63166a06e2d8c6940151657aa7c40b6cbd1de667.
  Python stdlib, accepted arguments: --accepted path to copies of
  the two separately published pinned archive/terminal sources;
  add --replay to compile and directly evaluate all four sequentially.
  New direct sources sit beside the checker. Default performs exact
  support and arithmetic checks, not evaluation. Replay checks
  fixed arguments, prior printed direct spare tails and strict caps.
