# Independent checkpoint and remaining-gate audit

## Checkpoint and decision

Reviewed research commit `b43f9f899523fc2b2935c645619a8fcd8eaf8b56`
against published main `5fac5689a79f0b52b2b4accd1301d22e9b6ac9ef`.
The eighteen row maxima and item labels are unchanged. Exact rational
addition gives

\[
88+\frac{39}{8}=\frac{743}{8}=92.875,
\qquad
100-\frac{743}{8}=\frac{57}{8}=7.125.
\]

**The checked evidence supports integrating this as the stated research
checkpoint. No new score is assigned by this audit.** The recommendation
covers the score arithmetic, the specified complete evaluator replays,
the complete current-conservation archive check, and the integrity of the
named original-calculation receipts. It is not a fresh proof of every
inherited theorem or a complete replay of every changed repository file.
This is internal independent review, not external referee approval.

## Fresh exact checks

The reviewer independently ran both complete default evaluator verifiers:

```sh
python explore/circuit-general/holomorphic-cube-api/verify.py
python explore/circuit-general/bulk-fourier-api/verify.py
```

Both exited with status zero and reproduced their original complete
certificates without rewriting them. The first checks grounded original
currents and their derivatives, omitted-edge cofactors, odd-dimensional
orientation, complete small integrals, repeated insertions and rejection
of incomplete atlas levels. The second reconstructs the original grounded
Gaussian, covariance contacts and full exterior forms. The captured logs
and hashes are in [the evaluator receipt](2026-12-12-evaluator-replay.json).

The separate [audit replay](verify_20261212_score.py) imports neither the
K3,4 current assembler nor its integration code. Using exact `Fraction`
arithmetic it checks:

- All eighteen row maxima, labels, scores and exact gaps at the pinned
  commits.
- Twenty-nine source/archive/log hashes recorded by the sixth-order,
  arbitrary-flavour and K3,4 complete-replay receipts; the K3,4 full scalar
  log hash is checked separately as well.
- Every original edge, source degree, period channel and nonzero
  coefficient in the K3,4 current archive.
- All eight original vertex conservation equations in both period
  channels, including the grounded vertex, at all 27,456 possible
  degree-seven coefficient positions.
- All thirteen historical-source current values, including the nonzero
  edge-14 value

\[
-\frac{161078729243}{6129723600}\pi^3
+\frac{355119091}{133436160}\pi^5.
\]

The archive contains exactly 13,272 nonzero rational current coefficients.
Its full scalar replay remains the earlier, separately recorded
166-representative calculation with 500,510 ordinary and 690,757 raised
terminal moments. Hash checking and the fresh polynomial equations do not
relabel that earlier integration as a new one. The new exact receipt is
[2026-12-12-score-audit.json](2026-12-12-score-audit.json).

## Original score gates

| Row | Current | Maximum | Exact gap | Remaining distinct requirement |
|---|---:|---:|---:|---|
| A1 | 61/8 | 8 | 3/8 | Remaining theories and defects through four loops, including their original insertions |
| A2 | 15/4 | 5 | 5/4 | Eleven original complex-two-dimensional kernels, remaining complex-three-dimensional bare/current tensors, the complete historical twistor census, and the other retained insertion sectors |
| A3 | 71/16 | 5 | 9/16 | Primitive six-loop cores and higher-loop kernels outside the proved families; unrestricted inserted-source polynomial in the separate complex-three-dimensional sector |
| A4 | 15/4 | 4 | 1/4 | Higher quantum line couplings, fourth-order and higher crossings, other defects, and retained scalar-closure requirements |
| A5 | 3 | 3 | 0 | Original admitted bulk evaluator gate complete; other rows retain scalar closure, efficiency and defect scope |
| B1 | 23/4 | 6 | 1/4 | Complete expanded level-36 brane representative with every physical descent column |
| B2 | 45/8 | 6 | 3/8 | Complete sixth-order five-dimensional cubic coefficient |
| B3 | 6 | 6 | 0 | Stated normalization, second-moment and extended charge/theory gates complete |
| B4 | 95/16 | 6 | 1/16 | Remaining direct physical-color higher-order compositions and ten-dimensional anomaly-class limitation |
| B5 | 61/8 | 8 | 3/8 | Retained Kodaira–Spencer exchange, twistor type-I, closed BCOV and eleven-dimensional counterterm sectors |
| B6 | 29/4 | 8 | 3/4 | Quantum brane differential and independently normalized punctured-bulk comparison; no duplicate B1 representative credit |
| C1 | 4 | 4 | 0 | Original sourced finite-cutoff composition gate complete |
| C2 | 6 | 6 | 0 | Original positive-integer, strictly convergent K5 gate complete |
| C3 | 4 | 4 | 0 | Original all-order integer-pole period and vanishing gates complete |
| C4 | 5 | 6 | 1 | Complete twisted image of the physical supersymmetric higher-derivative action |
| D1 | 37/8 | 5 | 3/8 | Retained author decisions, external referee review and hosted Reader publication |
| D2 | 9/2 | 5 | 1/2 | Retained author decisions, external review and hosted Reader publication |
| D3 | 4 | 5 | 1 | Remaining physical/manuscript scope, author decisions, external review and hosted Reader publication |
| Total | 743/8 | 100 | 57/8 | All original full-mark conditions retained |

The grouped gaps independently sum to

\[
\frac{39}{16}+\frac{29}{16}+1+\frac{30}{16}
=\frac{114}{16}=\frac{57}{8}.
\]

Internal agent reviews cannot discharge the existing external-referee
requirements. Their numerical allocation within each D row is not separately
specified, so this audit does not invent an internal-only numerical ceiling.

## Level-36 route and nonduplication

The exact arbitrary-flavour onset
`(k+1)(N+k+1)` and original stabilization were already credited under B6.
They are not new B1 results. The remaining distinct B1 task is to expand the
level-36 representative completely and verify every original differential
identity, including the terminal column and its Berezin normalization.
A complete accepted calculation can therefore be assessed against the
remaining B1 quarter-point without repeating the onset theorem.

The existing stable formula uses eighteen auxiliary flavours and columns
zero through nine. Its centred seed contains 633 trace products, and its
first formal physical residual has 7,222 trace products before rank-two
evaluation. The published source gives a finite construction, but not its
complete expanded archive. The arbitrary-flavour theorem establishes
existence at three auxiliary flavours because `18 < 24`; the existing stable
`descent.py` is not valid at that flavour number. A new effective contraction
or exact factorized construction must retain every original endpoint and
physical-differential term. A single expanded column or additional finite
existence control does not complete this gate.

## Scope and documentation corrections

Sixteen original gate cells are retained literally from the main baseline.
A2 changes the historical residual count from 420 to 419 after graph 58;
B4 replaces its resolved all-order sign question with the derived sign and
retains the separate physical-color and class requirements. Neither change
weakens the original subject of the gate.

Three current inventory summaries are stale, although their exact underlying
receipts are explicit and no full-completion credit is claimed:

1. A2's gate text describes the 256-value checkpoint. The frozen
   `twistor-completion/census.json` and its README describe 412 of 555 values,
   leaving 28 four-spoke and 115 five-spoke values at this pinned commit.
2. B2's gate text still says 2,750 decorated four-loop placements. The
   complete three-series-parallel-graph calculation closes 165 of them.
   The remaining workload is exactly 2,585 placements and 4,373 bare
   six-loop scalars with nonzero full color.
3. The root README lists Paper III as 35 plus 16 pages. The actual retained
   PDFs have 38 plus 27 pages, consistent with the later manuscript receipt.

Updating these inventories and merging the already reviewed checkpoint
changes its publication status, not its scientific score. The complete
sixth-order census, partial twistor census, single fifth-order functional
and repeated evaluator checks continue to receive no extra credit here.
