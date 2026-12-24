# Fourteen-to-sixteen loop source-only postprocessing

This alternative is independent of the machine's absolute directory layout. It is source-only: do not ship predecessor raw rows, exact numerator tensors, nodes, or moments as part of this packet. There are no new physics outputs here. The private in-place acceptance candidate is unchanged.

## Prerequisites

Use a Linux environment with Node.js, Python 3 (with NumPy for directed contraction), GNU hashing/flock/taskset utilities, and same-filesystem durable rename/link. Choose any `PREREQ_ROOT` and stage predecessor outputs there by the **relative** names in high_pins.json and directed_deps.sha256; verify all hashes before use. Those relative names are keys of the existing reproducibility manifests, not required filesystem roots. They identify the original fixed-source Newton degree-16 tensors, limiting and pure-source compact tensors, first-boundary-jet tensors, actual r2/r3 low source tensors, and positive-moment evaluator and assets. Reconstruct them with their respective predecessor source releases rather than substituting published interval boxes. For the original inert r4 validator use the exact bytes of the approved unit/pilot scorer. Do not silently remint a changed predecessor or change hash metadata.

The prepared evaluator still comes from the original pinned source SHA. The adapter replaces **one and only one** baseline-path assignment with a required absolute path supplied at runtime via HT_R4_BASELINE_COMPACT; the driver sets that variable itself after verifying what lives under PREREQ_ROOT. Nothing else in the evaluator changes. The transformed evaluator is byte-identical across valid relocations and independently rederived on every acceptance check. The positive moments and their receipt are copied into the prepared tree under their original filenames and reverified before contraction. Accepted leaf artifacts use only sibling-relative links to prepared bytes; transfer the prepared tree and leaf together. A new prereq root still needs the reproducible predecessor bytes, and the exact directed-error box checker still requires it for validation.

## Two separately approved commands

Do not run either command while raw production is active. Require clean EXIT0, all 916 sealed tiles, no open stage, final canonical tiles.sha256, and explicit authorization for exact prep:

    bash prepare_post4.sh --authorized-prep-only RAW NEW_POST_DIR PREREQ_ROOT

Post acquires the existing raw lock with no raw writes. It validates all row/seal metadata, merges low k=0,1,2, checks heldout width (11,4,13,6) at both good primes, validates all exact high inputs, and checks all 83,521 independent fixed-source equalities before sealing prep and high arrays. Keep stdout/stderr outside NEW_POST_DIR because this command creates that directory. A failed preparation is not a completed stage.

Only after prep PASS and separate approval:

    python3 run_directed4.py --authorized-directed-only NEW_POST_DIR PREREQ_ROOT

The runner verifies the whole prepared chain, works sequentially on one pinned CPU, uses a 45-minute aggregate and 5-minute call cap, and cannot overwrite an accepted box. All eight directed results must pass the separate rational-bound checker before atomic sealing. This acceptance is a rigorous receipt-budget reconstruction with pinned numerical center implementation, not an independently recomputed center and not an all-g topology proof.

## Smoke (does not run the evaluator)

    python3 portable_smoke.py PREREQ_ROOT/ht_all_even_subleading_sinf1_20261221/moments_eval.py

It verifies predecessor byte pin, checks exact one-line transformation, rejects a mutated predecessor, compiles syntax and prepares a relocated file in a temporary directory. The transformed evaluator SHA is cd6ad1d2cd9061394a475c3c225d069619891535adc9fbd76fa5ecbcc52f0f76 for the currently pinned source. No raw, prep, contraction or phase check is launched.
