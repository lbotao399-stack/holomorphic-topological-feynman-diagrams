# Independent review of the recursive scalar reduction

Date: 2026-12-11. Scope: the optional recursive FORM/FORCER route and the
complete original graph 49 polynomial in
`explore/circuit-general/missing-core-scalar-20261209/`.

## Result

The implementation preserves the original mathematical input. A fresh
reconstruction reproduces every graph 49 coefficient and every archived
metadata field. A separate fresh-directory FORM run reproduces the complete
archived recursive verification receipt. No original five-loop kernel is
declared evaluated by this review.

The machine-readable evidence is
[`2026-12-11-recursive-scalar-independent-replay.json`](2026-12-11-recursive-scalar-independent-replay.json),
SHA-256 `7ea52516b1a4eba5d1140b2cd4820b52385f8390a0acbccbc4fc53228756045a`.
It pins all reviewed implementation and archive bytes before and after the
bounded checks.

## Dependency correction and option semantics

The one-line `forcer-triangleS1.patch` changes the final recursive loop test
from the bare dollar variable to the expansion of the procedure's existing
`doloop` macro. The same procedure defines this macro as `FORCERdoloop`, sets
and tests that variable while applying its recurrence, and uses it in
`ModuleOption maximum`. The patch changes no recurrence coefficient or
integration-by-parts identity.

Reversing exactly that occurrence inside `triangleS1` recovers the complete
pinned upstream source digest:

`83db600006e207ee8e5d0f30d8493e1f038d58ce0faa485320dd3ad18c217f37`.

The corrected dependency digest is:

`5ad76e0e6bc34768906cf8c5047a1d99db927c7f767b0d7d4518833a6aac6fbf`.

`four_loop.py` emits optional `DIAMONDSMETHOD` and `TRIANGLESMETHOD`
definitions before including FORCER. The definitions are part of the
generated input covered by its existing manifest hash. Omitting both
arguments preserves the previous generated input. Exact reduction,
dimension transport, master-depth checks and regulator cancellation are
unchanged.

## Fresh complete scalar controls

The read-only replay used a new temporary work directory with no prior FORM
job cache. It rediscovered the six ordinary basis masters and every Gram
insertion, compared the entire rational master vectors before expansion,
and reproduced both finite scalar values:

\[
q=3:\qquad
-\frac{73}{2}\zeta(3)-\frac{65}{2}\zeta(5)
+\frac{147}{2}\zeta(7)+\frac{25}{6},
\]

\[
q=7:\qquad
-\frac{687732763}{997920}\zeta(3)
-\frac{11385931}{18480}\zeta(5)
+\frac{550599}{400}\zeta(7)
+\frac{109885461859}{1385683200}.
\]

Both complete master vectors have pole order three; all regulator poles
cancel in the final scalar results. The full newly calculated receipt
equals `recursive_verification.json`, including its dependency and source
hashes. That receipt's SHA-256 is
`4fcc6a1e5ee564b95cc6a6f4c7707b9b93792fc653ecc5d39d2d377f539e3eee`.

## Complete graph 49 reconstruction

The independent run used the original scalar `CoreSampler`, one thread and
no reconstruction checkpoint. It reconstructed all 453,858 coefficient
slots using the three distinct primes

\[
2147483647,\quad2147483629,\quad2147483587.
\]

Their product and the strict twice-height bound satisfy

\[
9903519940736477367306812281
>
28341093004688054727528.
\]

Every one of the 175,671 nonzero coefficients, all zero slots, the original
ordered graph, all historical source components and the complete height
certificate reproduce the archive. The two independent rational fibre
integrals and both original density controls also reproduce their full
records. New original-sampler evaluations at all three primes reproduce
the modular checks. The same support, source, modular, fibre and density
checks were replayed for the unchanged graph 65 archive.

Graph 49's complete aggregate contains 133,557 nonzero scalar orbits under
its two graph automorphisms. Its full normalization denominator is
`60 * 6! = 43200`. Every proper edge face satisfies the existing strict
convergence check. The aggregation retains every original numerator term.

The complete graph 49 and graph 65 scalar reductions were attempted
elsewhere and were not duplicated. Graph 49's full reduction was later
terminated by `SIGKILL`; it has no completed scalar value. These checks establish complete
polynomials and a verified reduction route; they do not replace the
remaining full scalar integrations or add a completed kernel to the score.
