# Independent review of complete scalar batching

## Result

The reviewed batching preserves the complete original scalar contraction.
A fresh independent FORM run passed all 74 reference periods, including all
seven batches, equality of the full rational master vector with the unsplit
contraction, and equality with the independently archived scalar table.
No unresolved original five-loop kernel is counted as evaluated by this review.

The machine-readable replay and source hashes are in
[`2026-12-11-batch-scalar-independent-replay.json`](2026-12-11-batch-scalar-independent-replay.json).
The implementation was written by the parent agent and reviewed independently
by the `five_loop_completion` agent. All six inspected source hashes remained
unchanged during the checks.

## Mathematical scope

The reviewed files are
[`batch_scalar.py`](../../explore/circuit-general/missing-core-scalar-20261209/batch_scalar.py),
[`verify_batches.py`](../../explore/circuit-general/missing-core-scalar-20261209/verify_batches.py), and
[`batch-form.set`](../../explore/circuit-general/missing-core-scalar-20261209/batch-form.set).
The existing `four_loop.py`, `original.py`, and `complete_cases.py` were also
inspected and are byte-identical to their published versions in
`e26b1e6136d096cbf7a2c6cb6df14c62f6131bc6`.

`original.aggregate` retains every nonzero orbit of the full reconstructed
numerator. Its graph-automorphism sums, all scalar factorial factors, and its
single common denominator are inherited unchanged. Omitting the cut-edge power
does not identify distinct homogeneous scalar powers: the omitted power is
fixed by the unchanged total degree and all remaining powers.

`reduce_batches` assigns the distinct nonzero orbit list to consecutive,
disjoint slices. Each slice includes its complete integer coefficient and the
same full denominator. The receipt identifies the entire ordered contraction,
its denominator, its batch size, the original input, and the actual toolchain.
Successful coverage requires both the full orbit count and every batch.

Each FORM output is parsed into complete rational functions over `QQ(ep)`.
Unknown independent tags and masters outside the verified basis are rejected.
The serializer clears rational coefficient denominators exactly and checks
its own round trip. All master rows are added in the exact rational-function
field before dimension transport. The published transport and final Laurent
calculation remain unchanged, including their pole-depth limit and rejection
of unresolved master functions, unavailable coefficients, and uncancelled
regulator poles.

The smaller FORM setup changes only exact sorting and scratch buffers:

```text
SmallSize 8000000
SmallExtension 10000000
LargeSize 32000000
TermsInSmall 100000
ScratchSize 16000000
HideSize 16000000
```

The setup bytes are hashed into the toolchain provenance before basis discovery
or reduction. No coefficient, orbit, master, regulator order, or graph is
discarded by these settings.

## Fresh complete comparison

The verification was run in a newly created temporary directory, using the
actual FORM executable and the reviewed recursive-rule FORCER source tree:

```bash
python explore/circuit-general/missing-core-scalar-20261209/verify_batches.py \
  --form /workspace/scratch/3309fbe4d210/dependencies/form-5.0.2-x86_64-linux/form \
  --forcer /workspace/scratch/3309fbe4d210/dependencies/forcer-recursive
```

All 74 archived `Z5_q3` periods participate with nonzero signed integer weights.
The seven complete batches use sizes `11,11,11,11,11,11,8`. Every rational
master coefficient equals the unsplit 74-period contraction. The final value is

```text
-27*z3**2/2 + 1229*z3/3 + 1000*z5/3 - 12495*z7/16 - 92/3
```

It equals the exact weighted combination of all 74 independently archived
periods. The maximum pole order of the complete master coefficients is `3`.
The complete replay receipt agrees with `batch_verification.json`, including
all source and executable hashes; the process exited successfully.

## Partial results and cache integrity

A second new temporary directory exercised checkpoint behavior with the same
74-period contraction:

- Stopping after the first 11-orbit batch returns no complete master vector;
  both completion flags remain false and no `kernel.json` exists.
- Resuming with zero new batches preserves the same exact partial manifest.
- Changing the full denominator rejects the incompatible checkpoint.
- Deliberately corrupting the cached FORM output causes an actual rerun.
  The original output bytes and exact partial manifest are restored; the
  corrupted output is never trusted.

The implementation rechecks FORM source, output, setup, executable and FORCER
hashes when loading cached batches. It does not trust master rows copied from
an earlier progress manifest. Its final kernel file can be written only after
all batches are summed and the unchanged complete finite-value evaluation
succeeds. The graph-65 pilot remains an unfinished original kernel until that
condition is met.
