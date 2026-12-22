# Companion score for the two orders after the fourth

This is an alternative breakdown of the [registration table](../README.md#scoring-rules-fixed-before-the-new-calculation). Keep publishing the original score beside it. The starting checkout for this comparison is [6dc1c3d](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/6dc1c3d0215038d70013ac611181f316ab77deab). It has 30 on either scale. The solution through determinant eight on auxiliary strict fields is already in that checkout.

The fourth order awards points for each successive unrestricted equation. The next two lines give no partial information between complete orders. There is a natural unit for both lines. At fixed choices through earlier counts, one additional unrestricted primitive solves one more coefficient of a polynomial equation. In contrast a single auxiliary determinant step can cut across several physical orders. Only count a coefficient after returning to the calibrated action and lifting to the density and potential fields. Use simultaneous solutions, in an order closed under lower insertions. Count neither a wall restriction nor a consistency condition alone.

| Part of the original budget | Requirement | Maximum |
|---|---|---:|
| Fifth | One point per successive unrestricted count 1, 3, 5, 7, 9. The last includes the remaining tail and the complete fifth equation. | 5 |
| Sixth | One point per successive unrestricted count 1, 3, 5, 7, 9, 11. The last includes the remaining tail. | 6 |
| Sixth, genuine four loops | Classify the unrooted graphs for arbitrary exterior fields, with multiplicities and a proved vanishing filter. | 1 |
| Sixth, genuine four loops | Give an exact unintegrated four-loop rule for arbitrary polarizations and independently check a surviving nonplanar graph with all internal contractions summed at a regular point. A graph count or scalar period alone does not suffice. | 1 |
| Sixth, passage to scales | Exhibit a common coefficient quotient retaining a genuine four-loop term, with the full effective equation, scale composition, gauge comparison and residual Ward identities there. Give an exact test for which orders survive, including carries in the calibration. | 1 |
| Sixth, completion | Complete sixth order on all fields over the original ring once fifth order also holds. | 1 |

The three extra tests measure control of the new contact and its use in a quantum action. They may be earned only after the first sixth-order full-field equation. Complete solutions still earn the original 5 and 10 by equivalence, without requiring graph enumeration. All other lines, including the 55 points beyond sixth order, are unchanged. In particular there is no credit against those 55 for a quotient construction. At either completed endpoint replace partial credit by the line total, never add it again.

## Evidence on this branch

| Requirement | Earned | Evidence |
|---|---:|---|
| Registered fourth-order solution | 30 | [Main construction](../fourth.md) |
| Fifth through seven forms | 4 | [Simultaneous return](README.md#a-common-choice-of-lower-coefficients) and [full density](README.md#coupling-and-full-density) |
| Sixth through five forms | 3 | [All lower insertions](README.md#coefficients) and the same full-field lift |
| Four-loop enumeration | 1 | [Five cores and 22,834 candidate orbits](four/#graphs-and-weights) |
| Four-loop integrand | 1 | [Nonplanar check](four/#nonplanar-check) with 16 flows at each form count |
| Positive scales over the common quotient | 1 | [Exact coefficient ring and scale theorem](quotient.md) |
| Remaining fifth and sixth requirements | 0 | [Four open tests](README.md#what-is-still-needed) |

The companion total is **40/100**. The original total remains **30/100**. The difference is partial credit under a new breakdown. No completeness threshold has been passed on the original ring since fourth order. In particular the independent wall reductions earn no additional points.

Run `bash check.sh` in this directory to replay the new calculations. The tests check arithmetic, dimensions, finite ranks and graph examples. The cohomology and heat arguments also require the written proofs.
