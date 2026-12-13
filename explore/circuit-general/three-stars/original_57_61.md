# Original complex two-dimensional numerators for graphs 57 and 61

[Reconstruction and checks](original_57_61.py) use the historical
[census](../fiveloop/source_rank/check.py), including both components
of each balanced source. The [receipt](original_57_61.json) records
the original oriented edges, sources, core edges and digests. The
bivalent vertex is 6. Its two edges, listed below by original
zero-based index, are integrated at fixed total resistance.

| Graph | Chain edges | Core slot | Interpolation nodes | Nonzero terms | Largest absolute integer |
|---|---|---|---:|---:|---:|
| 57 | 3, 10 | 3 | 580,112 | 208,098 | 527,873,850 |
| 61 | 4, 10 | 4 | 431,300 | 158,394 | 1,819,770,480 |

Each row `[alpha, integer]` in `terms` gives the following contribution
to the resistance density in `core_edges` order, with $U$ the Kirchhoff
polynomial in the omitted-tree convention,

$$
\frac{\mathrm{integer}}{60}\,
\frac{\prod_{e=0}^{9} R_e^{\alpha_e-1}}{U(R)^7}.
$$

The ten powers sum to 35. Every nonempty proper edge subset with a
cycle satisfies the strict convergence inequality for every surviving
term, before combining scalar orbits. The receipt counts the 535 such
subsets of each graph by the minimum over terms of the sum of powers
on that subset minus seven times its cycle rank.

## Reconstruction

The [historical reconstruction](../missing-core-scalar-20261209/complete_cases.py)
uses [reciprocal interpolation](../series-fibres/RECIPROCAL.md) with
the [linear determinant bound](../twistor-linear-height/README.md).
The original numerator has degree at most four in the chain fraction,
so multiplying by 60 clears the moment denominators.
The common modulus

$$
2147483647\cdot2147483629\cdot2147483587
=9903519940736477367306812281
$$

strictly exceeds twice the proved bounds $458707722498632612672323$ and
$21451461243297250931972229$ for the respective integer coefficients.
The signed reconstruction is therefore unique. Besides the modular
replays, each graph passes two grounded density comparisons and two
independent rational fibre integrations.

## Direct integer determinant check

Use the receipt's `base` and `slope` vectors for an affine resistance
line parameterized by $z$. Multiply the total on the split chain by
24 and set its original segment fractions to $j/24$ and $1-j/24$.
At fixed $z$, the original numerator is a constant prefactor times a
$24$ by $24$ determinant linear in $j$. Its degree is at most 24.
For $j=0,\ldots,24$ all fifth forward differences vanish. This proves
degree at most four on that fibre, including endpoints by polynomial
continuation. Denote those determinant values by $d_j$. The exact
chain average is the prefactor times

$$
\frac{7d_0+32d_6+12d_{12}+32d_{18}+7d_{24}}{90}.
$$

The Jacobian contributes one further factor of the total chain
resistance. The resulting numerator and the archived sum each have
degree at most 25 in $z$. Agreement for $z=0,\ldots,25$ checks their
identity on this whole line. This additional check uses 650 integer
determinants per graph. Uniqueness in all ten variables follows from
the complete modular interpolation and the strict coefficient bounds.

## Replay

Run from this directory with the dependencies for the historical
reconstruction. The default command reconstructs both archives
and checks every field of the small receipt.

```sh
python -B original_57_61.py --output /tmp
python -B original_57_61.py --output /tmp --verify-archives
```

The second command checks existing `case_057_polynomial.json.gz` and
`case_061_polynomial.json.gz` without repeating interpolation. Digests
use SHA-256 on the uncompressed JSON with sorted keys and compact
separators. The scalar integration is a subsequent step.
