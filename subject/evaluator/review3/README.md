# Evaluator review 3

Two independent AI reviewers tested the [bulk](bulk/) and [mixed](mixed/) routes against commit `15b8ec4d`. The original failures are preserved in [bulk/before.log](bulk/before.log) and [mixed/before.log](mixed/before.log). The corrections are in the evaluator and htk. The two reviewers reran their own checks on the revised implementations. This record counts toward C1. It supplies no external referee report.

| Domain | Independent calculation | Replay |
|---|---|---|
| Local, any loop number, finite holomorphic words, balanced Fourier momenta | Green function and exterior forms, Dirichlet moments, sector recurrences, [proof](bulk/periods.md) | [Bulk comparisons](bulk/replay.log), [recurrences](bulk/semigroup.log) |
| Graph admission and two-vertex kernels | Direct subset test, 6,984 graphs with dimension or multiplicity choices. Sign and moment tests through 101 loops | [Capacity checks](bulk/capacity.log) |
| Heat faces, finite or infinite upper cutoff | Rational Gaussian bounds, both edge orientations, forced low polynomial budgets including 50 repeated slots | [Single-edge checks](bulk/capacity.py), [fallback](bulk/after.log) |
| Fixed and wall vertices | Edge-ordered wedge and scalar Gaussian elimination, 286 coefficients. Direct half-line integration, 480 coefficients | [Mixed comparisons](mixed/replay.log) |
| Local mixed, two radial faces and finite box | 97 graph admission checks, 11 integral enclosures and 60 positive-loop chain integrals | [Derivations](mixed/README.md) |
| Tree at either orientation | 82 integrated values, 246 densities, 120 fibres. Omitting the orientation changes 21 integrated values | [Test](../check_orientation.py), [log](../check_orientation.log) |

The [API](../README.md) specifies the cost counts and input formats. The local mixed result assumes (MA), coincident fixed positions at zero, projected wall sources and holomorphic words. Real current insertions are available at fixed positive times and with finite positive cutoffs. On a real tree the square of the current at zero momentum contributes $1/(2\varepsilon)$ and has no finite unsubtracted limit. A resource limit interrupting a certified procedure is reported as a failure.

The [full regression run](tests.log) passed 371 of 371 tests. From `subject/evaluator` with the project dependencies installed, run

```sh
set -e -o pipefail
export PYTHONPATH="$PWD/../../code" PYTHONDONTWRITEBYTECODE=1
python check_orientation.py | cmp - check_orientation.log
python check_mixed.py | cmp - check_mixed.log
for script in regressions forms halfline contracts chains integrals
do
    python "review3/mixed/$script.py" || exit 1
done | cmp - review3/mixed/replay.log
python review3/bulk/regressions.py | cmp - review3/bulk/after.log
for script in capacity replay semigroup
do
    python "review3/bulk/$script.py" | cmp - "review3/bulk/$script.log"
done
(cd ../foundations/periods && python check_kernel.py | cmp - check_kernel.log && python check_g.py | cmp - check_g.log)
python tests.py
```

See the [bulk](bulk/README.md) and [mixed](mixed/README.md) instructions to replay the original defects using an unmodified checkout of the baseline.
