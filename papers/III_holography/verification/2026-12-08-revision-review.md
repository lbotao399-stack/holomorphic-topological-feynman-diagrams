# Paper III revision record

This record concerns the current manuscript revision and does not recompute the historical `research-writing` scores.

## N.4: source notation reused in different sectors

The former README recorded N.4 as open because the source theories reuse `P`, `F`, `D` and `H`. The revision adds an explicit **Scope of notation** paragraph after the bulk setup in Section 2. It identifies the mathematical type and sector of the principal uses, while preserving the source formulas and introducing no replacement alias.

| Symbol | Local meaning | Explicit definition or scope |
|---|---|---|
| `P` | Tangent bivector | Section 2, bulk setup, `eq:bulk-setup`. |
| `F` | Meromorphic bulk background | Section 2, the same displayed equation. |
| `D` | Bulk differential | Section 2, the same displayed equation; Section 3's protected-detector discussion expressly refers back to this differential. |
| `D,E,F` | Traceless color matrices | Section 3, single-trace spectator fan; the new scope paragraph distinguishes these from bulk fields and operators. |
| `P_n` | Fan color polynomial | Section 3, definition before the character calculation. |
| `D` | Degree of a local operator | Section 3.1, local-redefinition selection rule; the new scope paragraph states this integer meaning. |
| `P_w` | Auxiliary meson | Section 2's giant-graviton complex and Sections 5–7. |
| `H` with a complex or grading | Cohomology | Sections 5–7, including the explicitly identified relative complexes. |
| `P` | Holomorphic scalar input to the curved-linking example | Section 8, explicitly specialized to `w_1` inside that conditional example. |
| `F` | Two-form polarization | Section 9.1, first sentence defining the strict field-strength model. |
| `P` | Trace-removal endomorphism | Section 10.3, the local primitive construction. |
| `H` | Tensor homotopy | Section 10.3, explicitly given as the sum of single-slot homotopies. |
| `P` | Exchange of the two defining line representations | Section 11.1, immediately before the full crossing color formula. |
| `H(theta)` | Unrestricted two-vertex scalar integral | Section 11.2, before its displayed expression. |
| `F(z)` | Integrated three-line scalar | Section 11.7, explicitly defined by its original real-plane integral. |
| `D(s)` | Auxiliary scalar integral in the old parity calculation | Supplement S.6, displayed integral defining it. |
| `D` in a Schwinger integral | Scalar quadratic denominator | Supplement S.6, S.8 and S.10; each local definition is displayed before use and has no relation to the bulk differential. |

This addresses the recorded ambiguity by explicit scope and type information. It does not assert that the paper now has globally unique letters, and it does not claim a fresh numerical writing score.

## Scientific and editorial changes

The new exchange and bulk sections include complete color operators, the original integration measures, exact endpoint values and independent rational interval controls. The graph-exhaustion proof retains the full gauge/ghost differential-form rule. The complete ordinary crossing, the conditional determinant-fusion crossing and their nonzero difference are stated separately. The same distinction now appears in the old `4d-cs-crossing/README.md`, `fusion.md` and `cubic-trace.md` continuation notices.

The main conclusion states the complete ordinary result and preserves the open quantum-line coupling calculation. Production criteria and build diagnostics were removed from the manuscript's certificate appendix and moved into the directory README and verification receipts. The new Gaussian explanation uses “tangent contractions of U−V.” The long reproduction table is in the supplement.

## Verification scope

`build.json` records the clean 35-page manuscript and 16-page supplement. `scientific_replays.json` records the exact commands and SHA-256 receipts of the three new scientific replays. `primary_sources.json` records the verified CWY source sections. `render-check.json` records the visual inspection of the final PDF pair. These receipts are finite verification evidence; the arbitrary-angle and graph-cancellation results rely on their written derivations.

The independent publication review, rather than this author record, decides whether the revised N.4 item and the bounded publication gates are closed. The quantum line's original Ward/derivative-coupling derivation and the other stated brane/bulk open problems remain outside the claimed completion.
