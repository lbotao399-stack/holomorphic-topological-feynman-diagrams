# Five exact selected six-loop coefficients via tight-diamond replacement

This evaluates **five members of the pinned 50-probe basis for homogeneous squarefree variations**, not all 50 and not the unrestricted six-loop contact census. All values below are ordinary affine coefficients in the stated rooted chart with bare normalization \(i^{L+1}\pi^{2L+3/2}\). Five remaining coordinate values are now fixed by these evaluations (45 selected values remain). The rank reduction remains scoped to the squarefree-variation ansatz.

| Target entry (zero based) | Source word | Rational | Coefficient of \(\pi^2\) | Coefficient of \(\pi^4\) |
|---:|---|---:|---:|---:|
| 5 | 001234 | 571/378 | -11057/42336 | 103/9408 |
| 5 | 001346 | -53/315 | 2917/105840 | -47/42336 |
| 5 | 002346 | 5/9 | -209/2160 | 863/211680 |
| 5 | 012346 | 506/945 | -55/588 | 209/52920 |
| 13 | 001456 | -433/2835 | 7811/317520 | -23/23520 |

In particular each is outside \(\mathbb Q+\mathbb Q\pi^2\) since the \(\pi^4\) channel is nonzero and \(\pi\) is transcendental. Together with the exact p/q same-mark ear examples, which span \(\mathbb Q+\mathbb Q\pi^2\) at six loops, this gives a certified at-least-three-dimensional rational span among concrete six-loop bare normalized coefficients. This is an even-zeta channel statement, not an assertion about odd-zeta arithmetic or the entire space of six-loop periods.

## Oriented physical reduction

Use the two-stage virtual tight-edge proof in the sibling tight diamond note. In entry 5, the block \(34,36,37,46,47\) has interior \(3,4\), terminals \(6,7\), and exactly the factor \(z_3z_4\) in all four tests. In entry 13, block \(45,46,47,56,57\) has interior \(4,5\), same terminals and factor \(z_4z_5\). Each replaces its five unmarked ordered slots by the physical \(67\) form with scalar factor
\[
 C(t_{67}^2-1/3),\qquad C=-3/2+3\pi^2/28.
\]
The two-loop scalar moment defining C was cross-checked monomial by monomial with independent exact tetrahedron and wheel/IBP solvers. The uniform finite-cutoff internal fiber replacement is justified in the tight diamond note; choose the original graph's physical marker outside the block, then the reduced weighted graph admits its own marker choice by common numerator/shape invariance. The ordered sign is positive in both cuts: entry 5 moves five block slots across two outside slots, entry 13 already has the block last. Root remains 7.

The resulting four-loop core edge orders and raw probes are:
- Entry 5: \(01,05,12,16,25,27,56,57,67\); probes \(0012,0016,0026,0126\) respectively.
- Entry 13: \(01,02,13,17,26,27,36,37,67\); probe \(0016\).

For a core probe call its normalized *raw tested* bare moment \(M_0\) and its normalized *raw tested* \(t^2\)-weighted moment \(M_2\), with mark \(67\). Then the six-loop raw tested contact is \(C(M_2-M_0/3)\). Convert to the ordinary affine coefficient by division by \(2!\) for the four source words with repeated 0, not for \(012346\). No conversion was hidden in the cut sign.

## Exact core solver and checks

| Entry | Core word | \(M_0\) channels | \(M_2\) channels | Bare/weighted dual orbits |
|---:|---|---|---|---:|
| 5 | 0012 | \((-8/3,347/1260)\) | \((-1646/567,2239/7560)\) | 126 / 1006 |
| 5 | 0016 | \((8/3,-347/1260)\) | \((1052/945,-319/2835)\) | 126 / 848 |
| 5 | 0026 | \((0,0)\) | \((-20/27,863/11340)\) | 0 / 969 |
| 5 | 0126 | \((0,0)\) | \((-1012/2835,209/5670)\) | 0 / 957 |
| 13 | 0016 | \((-4/45,0)\) | \((296/1701,-23/1260)\) | 124 / 673 |

The core replay groups signed exact forest/Wick numerators, divides by \(U^3\), and after planar inversion uses the tree-side dual position powers. The fused normal-square shifts the half-integer determinant pole \(9/2\to11/2\), retains integer exponents and contributes the \(1/3\) relative Gaussian/Gamma prefactor. The first two edges in each original core are parallel in the planar dual. Combine their Schwinger weights exactly by \(B(a_0,a_1)\), leaving a dual \(W_4\) (K5 minus two disjoint edges). Its two independent trivalent vertices integrate via the pinned odd-dimensional three-terminal star kernel, leaving two exact channels. On the position tree graph scalar convergence is checked by cotree powers \(q-a_e\) under measure inversion, not by incorrectly feeding raw position powers into the cotree convergence routine. The independent scalar replay compares position-star and dual momentum/IBP answers at eight half-integer W4 exponents, all exact. The separate bare-table replay recanonicalizes each core under all valid graph maps against the full closed 13-graph four-loop coefficient table, expands the original affine root shift, and recovers every \(M_0\) above.

Replays: [core solver](six_loop_tight_diamond_selected_core.py), [independent bare-table chart check](six_loop_tight_diamond_selected_bare_check.py), and [position vs. momentum scalar check](six_loop_tight_diamond_selected_dual_check.py). From a repository checkout, run the core solver with the entry and the **core** word in the second table as arguments, e.g. `python subject/foundations/bv/marked/six_loop_tight_diamond_selected_core.py 5 0012`. It uses NumPy and GCC/as/ld for its exact-integer accelerator. All five returned exact affine triples in a separate cold replay. The [rank proof](six_loop_squarefree/squarefree-rank-proof.md), [diamond evaluation](tight_diamond_effective_propagator.md) and [independent prism angular periods](prism_p_terminal_polynomial.md) give the input conventions.
