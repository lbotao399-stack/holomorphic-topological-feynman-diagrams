# Individual q19 membership across deficit pockets by strict position propagation

Use the original 477 checked positive-deficit q19 labels as the only seed. In the quotient of the real period values by the known Q-linear span of pi^5 and pi^7, their coordinates are zero. The method uses only exact same-pole position identities and never treats an unresolved earlier orbit as known.

For each newly known label, generate its canonical one-transfer neighbors, as well as the label itself, and test all possible ordered integrations/reference pairs for the scalar position IBP relation. Retain a row only if its original tuple is convergent and every one of the six uncombined shifted tuples passes the strict edge, triangle, and K4 bounds. Nonpositive terms belong to the established direct span, so remove them only after checking convergence. Canonicalize all remaining labels and preserve their signed integer weights. Limit the initial enumeration to these neighbors; no exhaustiveness over all strict position rows is asserted.

After removing proven memberships, a one-coordinate nonzero row forces its remaining label. A two-coordinate row gives an edge with nonzero rational ratio between the two quotient values. Propagate exact ratios across each connected component. If an anchor is zero, or two paths assign different rational multiples to a common coordinate, the entire component is zero. A mismatched ratio multiplies a representative by a nonzero rational, so this inference holds in the Q-vector quotient without any positivity, modular-to-rational, or transcendence assumption. Each wave is simultaneous: newly proven labels are not removed from relations until the next wave, except for the anchor operation just described.

Verified exploration:

| Wave | Neighbor-source candidates | Cumulative distinct position rows | Newly proven | Newly proven outside first two deficit pockets |
|---:|---:|---:|---:|---:|
| 0 | 7,145 | 38,405 | 1,499 | 1,489 |
| 1 | 18,014 | 119,734 | 1,712 | 1,637 |
| 2 | 24,163 | 225,931 | 4,702 | 4,597 |
| 3 | 54,321 | 434,586 | 8,379 | 8,285 |

Three waves prove 8,390 total individual memberships including the 477 seeds. A fourth wave gives 16,769 total including seeds, with 16,008 in other positive deficit strata. These counts are a scoped lower bound on membership coverage, not a global rank or full q19 span claim. The replay defaults to three waves and accepts a fourth via an optional flag (after the seed-label path).

A single original row already crosses the boundary. Take the exact convergent direct source 1288766667 and integrate at vertex 1 with reference 0 (zero-based labels). Its six individual shifted terms are strictly convergent. After removing the direct terms, the unchanged signed coefficient ratio gives
`I(2288666667) + 2 I(2288756667) = 0` in the quotient. The left label is in the original 477; the new target has sorted deficits (1,1,2,7,8). See k5_q19_position_bridge.py for the standalone one-row certificate (script argument is the original seed TSV/text path). It does not depend on a large solve or on the propagation implementation.

In physical period notation, the same small bridge is
`I(2288666667)+2 I(2288756667) = -I(1288766667)+(2/15) I(1289765667)+(13/15) I(1388666667)`.
All three periods on the right have minimum deficit zero. The singleton for the antecedent 2288666667 can also be recovered by calling the first-pocket solver's `witness` on that label (129 original rows in the current deterministic pivot convention); a short coefficient formula for the antecedent is not claimed.

## Five-wave compact replay

Run `python k5_q19_position_propagation_compact.py k5-q19-pocket-477-labels.txt` for five exact waves. The fifth wave adds 14,451 labels after 91,143 local source candidates, with 708,872 cumulative strict position rows. It ends at **31,220 individually certified memberships**. The fifth new-label SHA-256 is `aeb14a6d5b6df052e7a8ada16b15508fd13ce18d81aab5cc86e328f8e3e49cc2`. A fresh four-wave ordinary replay and five-wave compact replay independently agree on every overlapping wave; this is not full saturation.
