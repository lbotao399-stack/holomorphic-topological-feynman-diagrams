# Fourteen-loop source-only release
Public phase proof: b64b77a8. Smoke:
    
    sha256sum -c SHA256SUMS
    python part1_source/gauge_gates.py part3_receipts/coefficient_box.json part3_receipts/gate_config.json
    python part3_receipts/unit_gauge.py part3_receipts/coefficient_box.json

For regeneration, run `bash flatten.sh NEW_SCRATCH` and enter `NEW_SCRATCH`. The script verifies the top-level manifest, copies the three parts (including the required `high_signs.log`), and writes and verifies a *separate* manifest whose paths are flat. Candidate embeds the pinned fixed-source prefix and r3 suffix. Run one capped worker, then one post after raw EXIT0:

    timeout -k 10s 90m nice -n +10 bash run_grid.sh "$PWD/candidate.cjs" "$PWD/production"
    timeout -k 10s 45m nice -n +10 bash run_post3.sh "$PWD/candidate.cjs" "$PWD/production" STAGING_ROOT MOMENTS_EVAL_PY > post.replayed.log 2>&1
    python cold_post_box.py production post.replayed.log STAGING_ROOT > coefficient_box.replayed.json

Compare production tile and directed manifests against the immutable shipped copies; compare the exact coefficient intervals and normalization. On regeneration the anchor receipt uses portable `grid/` keys, so the anchor receipt SHA can differ from the original; both forms are accepted only after verifying the four exact grid output filenames and all dependency digests. To cold-check already completed outputs, run only the last command, passing the actual production directory and unchanged post log; it never writes to production. Note that all paths supplied in the post command are literal paths (except the displayed placeholders). Post tests 2-prime heldouts and 83,521 anchor equalities before integration.

Prerequisite mapping: use research-branch public n10_complete_positive_widths under explore/ht-frontiers/physical_even_path_obstructions and its fixed-source, limiting-source, first-boundary-jet, and twelve-loop source-only successors. high_input_digests.json lists exact generated tensors and local relative staging paths. Generate baseline compact controls with parent signed_grid.cjs full --emit compact_controls.json; stage as ht_n10_signed_compact_controls_20261221.json. Under ht_even_definite_newton_20261221 stage envelope.cjs, nodes.json and its SHA file, and the verified positive moment NPY plus receipt. MOMENTS_EVAL_PY is the arbitrary-scale S-infinity/B-jet evaluator; configure its baseline path to point to the staged file. Directed inputs listed in high_signs.log also require pin verification. Generate source artifacts rather than substituting numeric receipt files for tensors. No prerequisite arrays or raw archives are shipped.

The normalized box is 10^28 r^-7 Q(r,rz,0) at r=3; physical w=xi/3 and X=V6/3. Attach the published six-uniform score proof when interpreting the exact polynomial gates. Three release parts are each below 90 KiB, excluding this README and checksum manifest.
