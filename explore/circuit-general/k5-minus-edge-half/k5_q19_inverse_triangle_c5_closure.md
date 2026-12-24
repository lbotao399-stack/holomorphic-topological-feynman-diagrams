# Complete exact q19 saturated-cycle class

A saturated-cycle index tuple has a Hamiltonian cycle of edges with maximal allowed alpha=9 at doubled pole 19. Every such orbit is found by fixing one labeled Hamiltonian cycle and making positive assignments of total 12 to the other five edges; canonicalization and strict convergence yield exactly 38 positive-deficit orbits (16/15/7 by minimum deficit 1/2/3). All 38 were absent from the previous pinned lists. Among them 35 satisfy the inverse-unique-triangle criterion: all 31 with minimum deficit 1–2 and four of the seven with minimum deficit 3. The other three are isolated by compact exact combinations of strict original marked cotree and position moves. They are outside the one-move class, not exceptions to the theorem.

The two, four and five original rows respectively for 2299929924, 2299929933 and 2299939932 reduce to 39, 44 and 45 q19 inverse-triangle terms and a single q17 term (2288828823) with coefficients 6/17, 4/17 and 1/17 respectively. Physical RHS manifest SHA f0d8397be806ee667449a0b6a4085d49748810faefe23a8831c6a53b5bd7b744.
That lower term is evaluated from one marked q15 predecessor 2277727722 and 14 inverse-triangle q17 terms; the q15 predecessor from three marked rows at q13 (base 1266626622, independently matched to its pinned full q13 value) and 38 q15 terms, 37 inverse-triangle and one standard nonpositive terminal term 1266737733. The compact chain never uses a previously certified but numerically unavailable positive period.
Uncombined tuples independently checked against all 1022 proper cuts: one at pole 13, 125 at pole 15, 125 at pole 17 and 128 at pole 19. The minimum doubled margin is 1 at every pole. Exact coefficients (pi^5, pi^7) for the three residuals are:

| label | pi^5 coefficient | pi^7 coefficient |
|---|---:|---:|
| 2299929924 | 17902944270105481/25926268465541283840000 | -33421/479157288960 |
| 2299929933 | -165603551613904819/9722350674577981440000 | 310129/179683983360 |
| 2299939932 | -3791091782588183/1620391779096330240000 | 7103/29947330560 |

The `k5_q19_inverse_triangle_c5_closure.py` replay computes the full 38-row table (`k5-q19-saturated-c5-all-38-values.tsv`), with sha256 5fe3ba8adf837aaa199330cc1e0d3e9844196034e4fd874ffd6b6be9fc632310. It checks all available inverse-star gauges agree on each of the 35 directly eligible orbits. The three extra witnesses raise the project-wide positive q19 membership union to 113,548.
[Census baseline](k5_q19_inverse_triangle_census.md) and [compact original-row replay](k5_q19_inverse_triangle_c5_closure.py), with an independent cold check of all 38 rows and the strict cuts. The three new labels are absent from each of the four previous manifests.
