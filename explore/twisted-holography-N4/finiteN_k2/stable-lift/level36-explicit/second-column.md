# Level 36, second descent column

The [coefficient replay](second-column-checks.json) covers **fifteen of the
forty** physical multiplicity blocks of the second descent equation.
For each listed block the archived solution satisfies
\(\Delta C_2=-Q C_1\) at rank two and three auxiliary flavours.
Block numbers are zero-based indices in the
[complete first-column differential](next-classical-checks.json).
Every term has eleven centred physical letters, two antifields and at most
two inverse empty-meson entries. The original vacuum \(\det(m)^2\) therefore
clears the denominators term by term.

| Stored block | Other blocks by relabelling | Zero inverses | One inverse | Two inverses | Total per block | Nonzero terms in the endpoint image |
|---:|:---|---:|---:|---:|---:|---:|
| 0 | 20, 29 | 7,107 | 24,739 | 32,274 | 64,120 | 584 |
| 1 | 31, 37 | 8,597 | 29,728 | 38,370 | 76,695 | 518 |
| 2 | 32, 39 | 7,037 | 26,514 | 35,870 | 69,421 | 716 |
| 3 | — | 13,062 | 42,691 | 51,066 | 106,819 | 4,557 |
| 5 | 21 | 14,940 | 49,180 | 60,354 | 124,474 | 5,112 |
| 10 | 15 | 16,235 | 54,129 | 66,628 | 136,992 | 5,072 |
| 24 | — | 16,480 | 54,300 | 67,354 | 138,134 | 5,554 |

Including the relabelled copies gives 1,398,593 second-column coefficients
and 35,933 nonzero target coefficients across these fifteen blocks.

The gzip files contain every coefficient of the stored representatives,
in the trace-word format of `original_words.py`. Tokens 100 and 101 mean
`y` and `h`. The listed permutations act on every letter, including the
exterior sign from reordering the indices of each field. The function
`second_column.moved` expands any relabelled block. The endpoint does not
act on the physical letters, so it commutes with each such relabelling.
The direct replay recomputes each target independently from all potentially
contributing terms of the first-column archive. That archive stores
\(-C_1\), fixing the sign of the new calculation.

## Four paths suffice for the highest inverse degree in these blocks

Cut the trace cycles immediately after marked rows, retaining all uncut
traces. A path contains its physical letters up to and including its final
marked row. At inverse degree two the input has three paths with tags
\(h,y,y\) in some order. For the candidate primitive take four paths
and alternate their target permutation over all 24 possibilities. Mark
two fixed rows by \(h\), the other two by \(y\). A second family instead
fixes the two target columns carrying \(h\) and includes a minus sign if
their row order is reversed. Both families have identically zero
inverse-degree-three endpoint image. The script checks this in the
distinct four-row permutation algebra before any path substitution.

To find the rational combination, weight each three-path contraction
by the sign of its target permutation and use the graded ordering of
the physical paths. The inverse-raising action from two \(h\) marks and
one \(y\) has zero signed sum. On the labelled three-path complex its
rank is 12, and the next map has rank 5 from an 18-dimensional space.
The signed sum is nonzero on the alternating \(hyy\) cycle and detects
the remaining one dimension. Thus the four-path search can work with one
coefficient per ordered set of physical words. Every record under
`alternating` gives the spectator traces, four paths, marked pair,
column-choice flag and rational coefficient.

The reconstruction then subtracts the actual full endpoint image and
solves the remaining inverse-raising equations by rational elimination on
three paths and then two paths. Equal paths require all their signed
reorderings. The inverse-preserving action reconnects paths, so it is
retained in every subtraction. The final residual vanishes after removing
only literal traces of individual centred physical letters. All nonempty
meson words survive the calculation.

## Reproduction

Run the following from this directory.

```sh
python second_column.py
python second_builder.py
python second_search.py
```

The first command applies the full endpoint operator to the stored
coefficients without using the search or its four-path ansatz. The second
reconstructs every coefficient from the four-path witnesses. The third
repeats the optional, more expensive sparse search. Search success is
certified by exact arithmetic. The search order carries no completeness
claim for other blocks.

This is a partial second column. The remaining blocks, subsequent columns,
terminal equation and normalized Berezin representative are open. No B1
score increase is claimed.
