# Actual q19 two-channel closure of the nonunit-deficit position rows

The input is the previously certified 31,220-label set, not the relative minimum-deficit data. Its sorted newline manifest has SHA256 `251f94c622462786c5d5aeb40732787f49c5d88c9de2c14c2987827813b0de45`. The compressed checkpoint is the Markdown-adjacent `k5-q19-31220-position-seeds.zlib.base64`. Decode it with `python -c 'import base64,zlib,sys; sys.stdout.buffer.write(zlib.decompress(base64.b64decode(open(sys.argv[1],"rb").read())))' k5-q19-31220-position-seeds.zlib.base64 > q19-seeds.txt`, then pass `q19-seeds.txt` as the positional argument to both replay scripts. The original bounded propagation replay that produced this checkpoint exited successfully and matched all existing wave digests. The checkers verify the full manifest hash before any arithmetic.

Assemble the original strict rows used and encountered while verifying the three-layer min2 graph, the min3 graph, and the bounded reverse-neighbor residual test. Every original source and all six shifted tuples must satisfy convergence before projecting out directly evaluated nonpositive labels. Some roots are valid position rows even if they did not enter the relative-lowering subproblems; they are included in this fixed finite table. It has 8,368 rows from the minimum-two graph enumeration and 23,430 from the minimum-three enumeration and residual neighborhood, 31,798 distinct overall. The table SHA256, including deterministic origin and coefficients, is `152c759bcce9a6e9de45846df538ac873baecd3d9f0d0ae5a05735cd44995a`. It does not include the full prior 708,872-row propagation table.

Project out the pinned labels and the exact direct span in each row. Each one-support row proves its last period in the span. For each two-support row, preserve the signed rational ratio between its two coordinates. Connected components anchored by a singleton or containing inconsistent rational ratios then contribute every remaining coordinate. Repeat simultaneously, using only labels proved before that wave except for the legitimate graph anchor propagation. Higher support rows are retained for future waves, not dropped. This is strict rational support closure, not exhaustive rowspace membership.

The relative-lowering sets and actual arithmetic result are separate:

| Relative set | Size | Already in pinned 31,220 | Newly proved | Total now proved in that set |
|---|---:|---:|---:|---:|
| Minimum-two labels relatively lowered to minimum ≤1 | 2,180 | 862 | 261 | 1,123 |
| Minimum-three labels relatively lowered to minimum ≤2 | 3,246 | 1 | 0 | 1 |

The wave counts were 298, 130, 55, 11, 0. The total newly proved was 494, including the 261 in the first row above and 233 outside the two specified relative sets. Therefore the pinned set plus the new result has 31,714 distinct actual q19 two-channel membership labels. The digest of the 494 sorted newline labels is `9fb8a1577d503b1d7a4db21fb977a0e243964c923f0151229b4ed8ceb978f702`, and the corresponding digest for the 261 minimum-two relative labels is `a4c483a368e52c4c31cca317e7995dd97c9dff229efe374a0cb9169fbc007a74`. This does not promote any additional minimum-three labels, certify all min1 values, or claim an exhaustive global span.

For a nonduplicate exact witness, use source 1488779283, integration vertex 2/reference 3 in zero-based vertex numbering. The original row gives
`−13 I(1388779383)+I(1389797823)−13 I(1488679383)+3 I(1488689283)+11 I(1488779274)−11 I(1488779283)−13 I(1488779373)=0`.
All six labels other than 1488679383 are in the pinned input; 1488679383 is not. The checker independently exhausts the 1,022 proper edge subsets of all seven uncombined tuples and obtains smallest doubled margin one. Both this witness and full closure replay exited successfully.

The largest surviving candidate for a further independently certified min1 seed is 1299968274: its unbiased two-row component touches 32 unresolved labels, 19 of which are in the relatively lowered min2 set. This is a possible benefit, not an additional proven seed. The script finds 27 such components; none gives a min3 anchor in this two-support analysis. A new marked-boundary pilot was not run because the existing closure already yielded substantive nonduplicate progress.

Replay: `k5_q19_nonunit_actual_closure.py <sorted seed manifest or concatenated base64>`; independent exact witness `k5_q19_nonunit_actual_one_row.py <same input>`.

The complete sorted output manifests are `k5-q19-actual-new-total.txt` (494) and `k5-q19-actual-new-min2.txt` (261). A repeated actual-scope run consumed the saved seed checkpoint and emitted both manifests with identical hashes. The 31,220 prior waves were not repeated for this verification.

