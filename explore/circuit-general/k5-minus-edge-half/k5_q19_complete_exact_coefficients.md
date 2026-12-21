# Complete exact half-integral K5 table at q=19/2

For the Schwinger normalization used in this repository, all 571,982 strictly convergent canonical K5 periods at q=19/2 were evaluated as exact pairs (A,B) in Q^2, representing A pi^5 + B pi^7. This is an evaluated coefficient table, not just a proof of membership in its two-channel span. Its 17 strata are the strictly positive minimum deficit and the 16 minimum deficits 0,-1,...,-15. The canonical per-stratum row counts and SHA-256 values are in k5_q19_complete_exact_depth_manifest.tsv. A digest in that manifest is for an individually sorted, headerless ASCII TSV of label, reduced numerator/denominator of A, and reduced numerator/denominator of B. Exponent labels encode the ten lexicographically ordered K5 edges. The manifest itself is SHA-256 1e68e023f3cb123aaca13ee72c4438828b710141d0abcbab1b63ad809b0db37c; this is a hash of the manifest, not of an independently merged global TSV.

| strata | number of evaluated orbits |
| --- | ---: |
| positive minimum deficit | 149,925 |
| minimum deficit 0 | 116,679 |
| minimum deficit -1 | 103,613 |
| minimum deficit -2 | 77,417 |
| minimum deficits -3 through -15 | 124,348 |
| total | 571,982 |

The calculation uses a finite analytic seed bundle and exact rational position-row arithmetic. The 43,986 nonpositive seeds are generated and evaluated reproducibly, with no opaque coefficient payload required. Exact independent proper-cut and positivity checks of that bundle use all 1,022 proper nonempty edge subsets. Positive data, minimum-deficit 0, -1 and -2 tables each have independently checked pinned hashes. For minimum deficit 0, the 207,021 retained original position equations were verified in both rational columns; the corresponding counts for -1 and -2 are 36,310 and 19,686.

The deeper reconstruction uses the pinned exceptional blocks of ranks 12, 30, 59, 90 and 229, then an ascending exact rational recursion. The complete deeper replay evaluated all 420 exceptional coefficient pairs using 20,103 distinct leaves from the minimum-deficit -2 table only. It rechecked 2,937 distinct retained original position equations in the unprojected rational columns and compared with eight independently evaluated conformal shape controls. Each of the 124,348 newly materialized deeper coefficients passed an exact strict positivity test. The independently launched writable cold run also exited zero, matched all thirteen deep hashes and all 110 independently evaluated shape controls (including the eight internal checks), and used approximately 467,052 KiB peak RSS. Further reproducibility is provided by the exact-source lock hashes in the script, and the independent cut/row checker for raw deeper files.

A depth-locality observation simplifies the dependency structure. In every position row all shifts move one unit toward the same reference vertex. If that vertex is the unique minimizer of the integer deficits, no shift can make the minimum smaller. Otherwise some other minimizer never increases, so no shift can make the minimum larger. Thus the depth support of an original row has width at most one, and the certified lowering combinations at depth k only use lower columns at depth k-1. This explains why the already evaluated min -2 tier suffices for the deeper numeric recurrence, with no additional primitive constants.

For a readable deep example, the label 1344666999 has minimum deficit -7 and exact period (205820835975/16306921761159243628544) pi^7. Direct completed conformal integration and a separate depth-lowering position-row computation gave the same pair. The mixed and pure channels in the related extremal family are separate finite-scope results; do not infer the same weight pattern for arbitrary K5 periods.

## Reproduction

1. Regenerate the five input manifest families and exact seed bundle with k5_q19_nonpositive_seed_replay.py (see its source-dir dependencies and --evaluate mode).
2. Supply the existing exact positive q19/2 TSV. Run the compact min-0 reconstruction with the residual-0 coefficient TSV. Run the compact shallow -1/-2 reconstruction with the positive table, min-0 table and the entire exact seed bundle.
3. Run k5_q19_deep_actual_pair_reconstruction.py POSITIVE.tsv DEPTH0.tsv DEPTH1.tsv DEPTH2.tsv --out-dir EXISTING_DIRECTORY. It authenticates all four lower hashes and writes depth3.tsv through depth15.tsv. Some original equations are checked before the first deeper per-tier digest; at low scheduling priority this can be substantially slower than the later ascending stage.
4. Use k5_q19_deep_independent_cut_row_verify.py k5_q19_complete_exact_depth_manifest.tsv EXISTING_DIRECTORY DEPTH2.tsv to check every deep label against all proper cuts, reconcile every deep TSV hash, and check independent exact original position rows. By default it checks all valid sources from a deterministic sample of depth 3 through 7 centers and one strictly lowering row at every depth 8 through 15 center. Use --all-rows for all valid position rows centered at all deep labels. The independent checker does not share the reconstruction's orbit, cut, or row-emitter implementation.
5. [The standard sorted merge script](k5_q19_merge_complete_exact_table.py) can assemble the complete canonical one-file TSV from the 17 mutually disjoint strata; the manifest alone doesn’t imply a global byte digest.

This establishes the q=19/2 K5 scalar result under the stated normalization. It is not a claim about arbitrary odd poles, all HT graphs or insertion structures, or a new irrationality theorem for odd zeta values.

## Complete sorted artifact

The root cold merge authenticated all seventeen disjoint strata and wrote one strictly ascending TSV with 571,982 rows and 42,580,575 bytes. Raw SHA-256: `b910e8db741fba7663cfb57d156430b15ed05ba480471356e87326222527f5e6`. Deterministic gzip (`mtime=0`, no embedded filename; 14,347,230 bytes) SHA-256: `0c6be3b50ac04bb9b723d127116b1b6b126a19d8afe6ac189cb702e35d1db686`. The hashes are different from the separately specified per-tier manifest hash. For the additional alternate-gauge control pass, supply `--controls k5_q19_extremal_negative_complete_110.tsv`.

The independent union-find cut and row verifier also exited zero on the root-produced files: 124,348 deep labels, all 1,022 proper cuts per label, and 14,458 independently emitted exact unprojected position equations in both rational columns. The minimum strict doubled cut margin is one in each deep tier.
