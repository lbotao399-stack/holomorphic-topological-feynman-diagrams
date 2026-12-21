# All 130 positive K5 all-negative-gap exceptions at q=21/2

Scope: the strict Schwinger-projective scalar at this pole, with balanced integer powers and the convention Aπ^5+Bπ^7. The separate census k5_q21_all_negative_positive_exception_census.py proves all-minus-gap positive cardinalities (28,89,13) at minimum vertex deficit 2,3,4, total 130. Ordered label digest a0612b58de847f979df6a41818461e2238ec920b505f7e26bc48ef843c0fb2c5. This resolves that entire exceptional class, not all 1,424,162 eligible q21 orbits and not the nonpositive class.

- First wave: 117 exception labels each have one strict original same-pole shifted row containing only that exception and nonnegative-gap direct anchors of minimum gap g=0 after exact canonical aggregation.
- Second and last wave: the remaining 13 each have a strict original same-pole row containing only first-wave exceptions and further g=0 anchors. All dependencies point strictly backward; no undocumented inverse of a large system is used.
- The union contains 414 distinct exact g=0 scalar anchors. Thirteen from the earlier first-three receipt were reused without re-integration in the final staged calculation; 387 new first-wave and 14 new last-wave anchors were evaluated. Each anchor has two distinct g=0 completed-triangle contexts whose exact rational coefficient pairs agree. The driver changes only the half-pole parameter of the previously validated q19 evaluator to q=21/2, not the integration identities. Peak RSS observed was ≈58 MiB under a hard cap below 1 GiB.
- Independent recipe replay verified all 1,022 proper nonempty cuts for every original center and shift, not merely canonical terms after cancellation. It independently checked 77 additional strict position rows, two nonproportional rows for each of the first three exceptions, exact positivity of both scalar-coefficient combinations, and the complete canonical label SHA. The "same-pole direction" means a homogeneous integration-by-parts identity among periods at the same q; no external q19 period table is needed as seed for this exceptional-class evaluation.

## Replay

In the following file names, no private state is required. The first two arguments of k5_q21_positive_exceptions_130_verify.py are the JSON recipes and TSV anchors. Its stdout is the canonical 130-row target TSV; proof-progress and extra row checks are emitted on stderr, so redirection hashes cleanly.

```sh
python k5_q21_all_negative_positive_exception_census.py
python k5_q21_positive_exceptions_130_verify.py \
  k5_q21_positive_exceptions_130_recipes.json \
  k5_q21_positive_exceptions_414_g0_anchors.tsv > regenerated.tsv
sha256sum regenerated.tsv
```

Recorded raw SHA-256:
- Complete 130 exact targets k5_q21_positive_exceptions_all_exact.tsv, 10,521 bytes: `8d7a651afea6cbc51c05f422d7b4891dc7a78118366effdb22d90d6cf55e5d27`.
- 414 g=0 anchors k5_q21_positive_exceptions_414_g0_anchors.tsv, 33,976 bytes: `8d79d0124e1a1f13e76e54c9a809d892ef5d44e8a333cf14c083e58a5b0d7808`.
- All original source recipes and other checked rows k5_q21_positive_exceptions_130_recipes.json, 32,467 bytes: `d0980b1370f1b65e403d257418ab5b8b286ae5a81eecc86e6640b3611e30ec23`.

To repeat the direct integration anchors as well, run `k5_q21_positive_exceptions_414_anchor_replay.py ANCHORS.tsv GEOMETRY_ENGINE.py`, using k5_q19_positive_gap_completed_triangle.py for GEOMETRY_ENGINE.py and the project geometry/core directories on PYTHONPATH. This optional replay verifies both completion charts per anchor, separate from the row/cut verifier's use of the supplied exact signed rational numbers.

Positivity is positivity of the complete signed combination Aπ^5+Bπ^7 for each orbit, certified with rational bounds on π. The individual rational coefficients A and B are not claimed positive.

A cold exact recipe replay independently recovered the 130 rows and verified the same 77 additional original equations; this clean canonical table was generated with stdout separated from replay diagnostics.
