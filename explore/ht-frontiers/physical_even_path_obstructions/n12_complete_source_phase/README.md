# Source-only exact r=2 release

No raw lattice, tensor arrays, binaries, or parent archives are shipped. Smoke:
    
    sha256sum -c SHA256SUMS
    python check_r2_topology.py receipts --export > coefficient_box.replay.json
    cmp coefficient_box.replay.json receipts/coefficient_box.json
    python certify_pure_boundary_r2.py receipts/coefficient_box.json

The receipt bridge checks the five directed receipts against the aligned tensor digest manifest, and checks the pinned exact high-channel inputs. This is a receipt check, not itself a rebuild of the tensors. For a rebuild see PRODUCTION_PLAN.md. The 411 canonical tile digests in receipts/tiles.sha256 cover 6,561 old points; the five aligned tensor digests and the complete 83,521 coefficient exact closure receipt are shipped. Compare rebuilt tile and aligned tensor manifests before numerical integration.

## Parent-input mapping

The prerequisite n10 public directory is explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths on research/ht-kernel-frontiers-20261220. Use its signed_grid.cjs full --emit compact_controls.json for the baseline, or its verified grid mode. Raw baseline SHA is a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0. The fixed-source all-even release supplies the pinned T1 scorer.cjs (0389bc5369583e52a66992bc83e6efe087c00d1c9df7d4730f05d1e94285aad1), its two Newton tensors k=0,1, exact refined nodes, positive moment cache, and envelope evaluator. Generate candidate5 with make_candidate.cjs using the pinned scorer and r2_production_suffix.cjs; to select this suffix copy it as r2_suffix.cjs in an isolated build directory beside the builder. Assembled candidate SHA: ecca619974423344c5d9d823abb9c53ef9e588661ab024cc26de7058b6278798.

The closure replay's --shared root is a local staging convention; its exact expected relative input filenames and SHA values are enumerated in receipts/full_anchor_closure_receipt.log. Map fixed-source Newton0/1, limiting k5, n10 pure-source 5–7, formal r0 source6, and first boundary drift B5 precursor outputs to those paths (or adapt paths only, preserving SHA). Use the same arbitrary-scale moments evaluator as for the directed B5 tensor. The receipt-only smoke does not need those large prerequisite artifacts. See the all-g theorem below for the actual signed physical phase.

## Complete physical positive-source phase

The [full theorem](ALL_G_PHASE.md) classifies the actual integrated twelve-loop amplitude at every positive source scale, not only its pure or zero-source boundary polynomial. In reciprocal scale y=1/g0 there are precisely two boundary entries, in (0.00196,0.00198) and (7.7,8.2). The counts of positive simple roots as y increases are 2, 1 and 0; boundary roots are excluded. Both physical branches are strictly increasing with g0. The independent proof uses exact bivariate Bernstein signs and strict log-concavity of the four-uniform density, rather than numerical tracking of a discriminant. Run `bash smoke_allg.sh` for the byte-matched exact coefficient bridge and phase checks.
