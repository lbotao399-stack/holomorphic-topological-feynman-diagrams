# Two exterior letters at frame degree zero through tenth order

Let $T=15,17$ and set the frame degree $h=0$ in the [mixed calculation](mixed-eight.md). In both cases the regular kernel of restriction to the punctured scalar complex vanishes at exterior count two. This concerns a single component of the obstruction.

For a nonzero normalized Laurent cocycle, choose the least signed degree $s=L-p$, then the largest pole $p$ there. Here $L$ counts commuting letters in the numerator. The [linear bounds](mixed-poles.md) give
$$
                  -\frac{T-3}2\le s\le1,\qquad
                  5\le p\le\frac{3T-3}2.
$$
Indeed the first four poles have respective ceilings $3,5,9,13$ on $T$. No term of lower pole can contribute to these equations. The differential preserves or increases $s$, so the first interval and the subsequent single degrees give diagonal blocks of a triangular matrix. We may sum their lower bounds on rank. Equivalently, a vector supported in the kernel restricts to a vector in the kernel of the first block. This restriction is injective by the full ranks of all subsequent blocks and the bounds on a detecting coefficient.

The [normalized differential](mixed-normal.md) over $\mathbb F_{1009}$ gives the following minors.

| $T$ | Signed degrees | Input | Output | Initial pivots | Additional rank | Kernel bound |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | $-6$ through $-1$ | 88,850 | 188,285 | 84,607 | 4,242 | 1 |
| 15 | 0 | 35,401 | 129,815 | 35,401 | 0 | 0 |
| 15 | 1 | 29,021 | 130,127 | 29,021 | 0 | 0 |
| 17 | $-7$ through $-2$ | 243,419 | 489,553 | 232,039 | 11,379 | 1 |
| 17 | $-1$ | 125,090 | 428,919 | 125,090 | 0 | 0 |
| 17 | 0 | 135,389 | 576,855 | 135,389 | 0 | 0 |
| 17 | 1 | 119,861 | 615,421 | 119,861 | 0 | 0 |

Consequently the rational normalized cocycle space has dimension at most one in each case. The [punctured period](mixed-period.md) supplies exactly one dimension in both, and its image is removed by the localization sequence. This gives the claimed vanishing.

Run `bash mixed-higher.sh | cmp - mixed-higher.log` for the [replay](mixed-higher.sh) and [ranks](mixed-higher.log).
