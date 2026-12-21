# Staged raw wrapper and live-run scope

The shell-independent Python wrapper is a reproducibility artifact, not a completed result. Synthetic recovery/corruption tests and syntax were passed before the separately authorized one-worker physical raw run began. The first sixteen-row tile closed at SHA-256 3878dce253ef69b8adc27ffeca4e2c887516f391da062df041b16a76aeff43fd. No physical raw tiles are shipped here, and this is not a claim that the 916-tile run, merge, fixed-source closure or integration has completed.

Verify release source bytes with `sha256sum -c SHA256SUMS` and run the fabricated recovery checks with `python smoke.py`. The file `worker.cjs` is pinned by the wrapper and can be rebuilt with `python build_worker.py NEW_WORKER_FILENAME` after fetching the adjacent validated candidate source. A grid invocation is a substantial workload and requires a separate decision; the built-in authorization flag is not a test command.
