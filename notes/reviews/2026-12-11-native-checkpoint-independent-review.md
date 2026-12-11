# Independent review of native FORM recovery

## Result

The separate [`resume_scalar.py`](../../explore/circuit-general/missing-core-scalar-20261209/resume_scalar.py)
driver passed a fresh complete 74-period comparison, an actual interrupted
FORM calculation followed by native recovery, and rejection checks for
incompatible recovery identities. The original mathematical reduction files
remain unchanged. The evidence is in
[`2026-12-11-native-checkpoint-independent-replay.json`](2026-12-11-native-checkpoint-independent-replay.json).
This review adds no completed original kernel or score credit.

## Scope and source review

`CheckpointCut` changes only execution of the scalar reductions that request
statistics. The original basis discovery, rational master arithmetic,
dimension transport, pole-depth limit, and complete finite-value checks are
inherited from the unchanged `FourLoopCut` implementation. The complete source
expression, independent tags, vertices, recursive-rule choices and FORCER
options are retained. The additional FORM instruction is
`On checkpoint 60s;`.

The [FORM 5.0.2 reference manual, section 4.1](https://form-dev.github.io/form-docs/v5.0.2/manual/#checkpoints)
specifies that recovery files are saved at completed module boundaries, with
the time option setting a minimum interval between saves. Recovery uses `-R`
and the same command-line parameters and input files; successful completion
removes the native recovery files. Consequently the production setting does
not guarantee a save during a single module that takes longer than 60 seconds.

Before accepting native recovery, the driver requires the saved job identity,
the complete generated FORM source bytes, the executable digest, every FORCER
source digest, the buffer-setup digest, and five Python-driver digests to agree.
An unrelated active reduction cannot be replaced silently. Recovery adds only
`-R` to the otherwise identical FORM command. A result manifest is written
only after a successful subprocess exit, and includes the full output digest.
An interrupted computation therefore leaves recovery data, not an evaluated
kernel.

The driver does not claim a mathematical certificate for the internal native
recovery bytes; those are FORM's execution state. They are used only to continue
the identical validated job. The normal full rational-master and final-kernel
checks still apply after FORM finishes.

## Complete mathematical comparison

The independent run used `verify_batches.verify` with `CheckpointCut` substituted
for `FourLoopCut`, a newly created temporary directory, and the same actual FORM
executable and reviewed FORCER sources as the earlier batch review. All 74
original `Z5_q3` periods were retained in seven batches. Their complete rational
master vector equals the unsplit contraction, and the full finite result equals
the archived 74-period combination:

```text
-27*z3**2/2 + 1229*z3/3 + 1000*z5/3 - 12495*z7/16 - 92/3
```

The complete master coefficients have maximum pole order `3`. Removing only
the additional checkpoint-driver provenance field makes the fresh receipt
exactly equal to `batch_verification.json`. The production source and all seven
inspected source/setup hashes remained unchanged during the review.

## Actual forced interruption and recovery

A separate temporary FORM job used a dummy polynomial variable `x`, the same
executable and exact buffer settings, and per-module checkpoints. A post-save
hook confirmed that `FORMrecv.tmp` had been written. The test then killed that
FORM process with signal 9 and restarted it with `-R`, using identical source
bytes and the same executable. This short control leaves the production
60-second setting untouched.

The recovered output equals the uninterrupted output byte for byte. Both
produce the complete polynomial

```text
x^16 - 8*x^14 + 28*x^12 - 56*x^10 + 70*x^8
     - 56*x^6 + 28*x^4 - 8*x^2 + 1
```

An independent exact symbolic comparison verifies every coefficient against
the product `(1+x)^8*(1-x)^8`. Successful recovery removes the native temporary
files. The output SHA256 is
`8713f8dacd777c6d464c934815cbee317917a1cf07ecc5881edc2207870220a5`.

## Identity rejection checks

Separate temporary guard fixtures used a dummy recovery-file marker and a
subprocess trap. Each of the following is rejected before FORM can be launched:

- Missing active-job identity.
- Changed complete generated FORM source.
- Changed source digest in the active identity.
- Changed buffer-setup provenance.
- Changed executable provenance.

These guards test the Python admission checks; the preceding polynomial test
separately exercises actual native recovery. The graph-65 production job remains
unresolved until all original scalar orbits and its final complete kernel have
been evaluated successfully.
