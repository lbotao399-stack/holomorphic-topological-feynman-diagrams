# Complete exact positive-deficit K5 table at q=19/2

All **149,925** strict canonical positive-deficit labels have exact coefficients in the position basis `(π⁵, π⁷)`. This is an individual coefficient computation, not just span membership. The separate 422,057 nonpositive labels are not an individually tabulated output of this replay.

| Minimum positive deficit | Rows | SHA-256 of the exact headerless stratum TSV |
|---|---:|---|
| 1 | 97,340 | `65a6fef4a36e1d8e0f05050d5650f921f44bcacc87f668f291c33d05321b459d` |
| 2 | 45,853 | `6a0f597fcd0b5cfb1fc82243ec02fb30d988214413cbd6173ebb2c497d8d4051` |
| 3 | 6,732 | `c5987f9ecc20989aeb76a4d5d0801186a3e7751d9a216017ec4ae03b70dc5b32` |

Two independent cold executions agreed on all three stratum digests. The sorted full 149,925-row table materialized by the second run has SHA-256 `131afeabdc234c53e1efb1285e4636da55c135b4287dfe87a27bf3ffdf38994a`. Columns are the ten-digit canonical label and two exact rational coefficients. Earlier sample tables overlap this table and do not increase its count.

At minimum deficit one, 68,755 values use the direct inverse-triangle evaluation and 28,585 use **strict rational original position equations**. For the latter the replay reconstructs 28,585 selected rows, verifies all 1,022 proper cuts of 137,876 uncombined inputs (minimum doubled slack one), and solves without using a numerically unknown old anchor. It uses the two exact higher strata and inverse-triangle or zero-deficit leaves. The entire minimum-deficit-one check uses 79,776 analytic inputs and 70,781 reduced integration signatures. Three established exact coefficient controls and strictly positive final-channel combinations are replayed. The inverse and noninverse subtables have respective SHA-256 `ca9abd86b9d1b337e15f139afe5cd683adb3b739f2423e763b64ed3a7cf7b8bf` and `a3a50b5e1a1376df1585194da6472b666246bcce264ac185bb2fc343638fd381`.

## Recreate the complete table

Concatenate, in order and without line separators:

1. the three [minimum-deficit-two recipe parts](k5_q19_min2_complete_exact_values.md), 164,452 Base64 characters;
2. the four [minimum-deficit-three coefficient table parts](k5_q19_min3_complete_exact_values.md), 220,788 characters;
3. the minimum-deficit-one recipe parts [1](k5-q19-min1-packed-recipes.zlib.b64.part1), [2](k5-q19-min1-packed-recipes.zlib.b64.part2), [3](k5-q19-min1-packed-recipes.zlib.b64.part3), [4](k5-q19-min1-packed-recipes.zlib.b64.part4), [5](k5-q19-min1-packed-recipes.zlib.b64.part5), 276,040 characters. Decoded and decompressed recipe SHA-256 is `2494b8013481f30346fbfacdd2daf3520055d983f2b017d7fd357c88d7cc1a59`.

With the repository's K5 geometry and three-point modules in the Python path, pipe the combined text to `python k5_q19_min1_complete_streamed_numeric.py --positive-out positive.tsv`. The [streamed replay](k5_q19_min1_complete_streamed_numeric.py) regenerates the deficit-two values in memory with pinned input and output checks, and does not require a network connection. One may alternatively pass `--files MIN2_RECIPE.tsv MIN3.tsv MIN1_RECIPE.tsv` with the decoded raw inputs. Cold CPU/wall times are machine-specific.
