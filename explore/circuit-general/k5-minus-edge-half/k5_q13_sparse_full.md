# Full exact \(K_5\) coefficient table at \(q=13/2\), without a dense solve

**20 December 2026.** The [exact sparse replay](k5_q13_sparse_full.py) reconstructs the two rational coefficients of \(\pi^5,\pi^7\) for **all 17,979 convergent scalar orbits** of \(K_5\) at the fifth nonempty half-integer pole. The generated [full table](k5-q13.tsv) is included. This is the full individual result, not just the [previous span theorem](k5_q13_span.md). There are 2,061,390 labeled inputs. The dependency repository is pinned to \(\texttt{a2a2f09724735498075b8050a9ec0b02d33f87c7}\); no conclusions are claimed about physical numerator access or higher poles.

## Sparse exact reconstruction

1. The direct evaluator computes 9,898 exact pairs. The [position-space singleton peel](k5_q13_peel.md) and [affine-cycle waves](k5_q13_affine_waves.md) recover 3,995 additional pairs by local rational divisions. Their independent outputs and cold checks are unchanged.
2. The residual 4,086 orbits have 32,149 distinct projected position-space rows. Their support graph has a 4,076-orbit connected component and ten isolated vertices, the latter explained by the [saturated-pentagon theorem](k5_saturated_pentagons.md). GF(2) preselection chooses 4,075 original integer position rows; a GF(1009) sparse Markowitz ordering finds all 4,075 pivots. No modular approximation to any period is involved.
3. Replay that exact pivot plan over \(\mathbb Q\) with the two rational right-hand-side columns, retaining sparse row incidence. This produces an affine parametrization in 11 variables (one from the giant component, the other ten isolated). The largest exact pivot row has width 34; the largest numerator or denominator in the normalized pivot equations is 476 bits and the factorization uses 373,455 coefficient updates. The full 8,081-column dense system is never formed. The [11 final master values](k5-q13-sparse-masters.tsv) are independently inspectable.
4. Add two exact contracted boundaries and nine lower-pole cotree shift/marked relations. Their projection onto the affine coordinates is an exact rational \(11\times11\) solve. The four lower \(q=11/2\) source pairs, checked in two independent cold replays, are pinned in [the structural note](k5_q13_sparse_structure.md) and source code. The two contracted boundary pairs, including the boundary \(1/q\) multiplier, are \((25/202752,0)\) and \((439/456192,1225/103809024)\). This fixes the giant coordinate and every isolated orbit.

The last verification uses the resulting rational table to replay **all 103,013 position-space equations**, not only the chosen pivots, and all 11 border equations, in both channels. It also certifies strict positivity for all 17,979 values with a rational Machin interval for \(\pi^2\). The [independent cotree checker](k5_q13_verify_all_shifts.py) separately checks all 43,417 lower-pole identities, including those involving only directly evaluated upper rows. It enumerates the 125 spanning trees from the six-edge deletions by a fresh connectivity test rather than the solver's cotree table. The [cold log](k5-q13-sparse-full.log) records the counts, arithmetic, and individual master coefficients.

## Regenerating the table

From this directory run
```
python3 k5_q13_sparse_full.py --tsv > k5-q13.tsv
```

This emits columns `orbit`, `pi5`, `pi7` in lexicographic canonical tuple order. The SHA-256 of the exact TSV **body** (header omitted, final newline retained) is
`e9e3b7b791f37d5ff3b2a4a4a5d581faca6ef25c88bf5097718316c88dca7067`.
The script asserts this digest; diagnostic lines go to stderr. Omit the flag for a compact replay with no full table printed. The result is verified by exact rational identities, not by recognition of approximate constants.

To reproduce the independent all-shift validation, generate the original pinned lower table and invoke the checker:
```
python3 k5_q11.py --tsv > k5-q11.tsv
python3 k5_q13_verify_all_shifts.py k5-q11.tsv k5-q13.tsv
```
