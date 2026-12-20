# Original-measure normalization for articulated boundary blocks

**Correction.** When an articulated boundary graph is assembled from $b$ individually normalized detached blocks, the orientation and matching factor computed in the closed real surrogate must be multiplied by (2^{b-1}) to obtain the factor between the original real Schwinger integrals. This applies equally to marked block coefficients and their finite image sums. A detached block by itself, ratios inside a block, and relative signs between sectors of the same whole graph are unchanged.

If the blocks have real vertex and edge counts (n_j,m_j), their detached periods have $\sum_j(m_j-n_j)$ original real Schwinger-time slots. The glued graph has $n=\sum_j n_j-b+1$ free real positions and $\sum_j m_j+1$ edges including the high root edge. Thus it has $\sum_j(m_j-n_j)+b$ real time slots. The normalized high factor already supplies one conversion, leaving (b-1) additional slots. Each original real time slot carries a factor two relative to the closed surrogate. The edge heat normalizations match, and no extra holomorphic conversion occurs: $\sum_j(n_j-1)=n-1$. The extraction is made in the same convention before changing pivot coordinates. The global finite-width error constants were already computed using the whole-graph factor (2^{E-n}), so they do not change.

| Quantity | Correct absolute normalized result |
|---|---:|
| Fixed signed rank-seven odd-ear gluing | $1/756$ |
| Named physical rank-seven gluing | $>1/252$ |
| Named physical rank-nine common-site gluing | $1/216$ |
| Fixed signed rank-nine distinct-site example | $1/1944$ |
| Named $k$-ear localization | (R_k(1+2r_k)/(9\,3^k)) |
| Named rank-eleven localization ((k=2)) | (R_2(1+2r_2)/81) |
| Certified named rank-eleven localization interval | (0.00014344226996<|K|<0.00036937089412) |

The named $k$-ear relative factor against its reference image remains (1+2r_k=2-12/(5k)+o(k^{-1})); its corrected absolute asymptotic is (5/[3^k k^2(k+3)!]). The standalone magnitudes (1/9) for the reference K4 and (1/84) for the marked odd-ear block, the reference (R_k), and the mixed ratio (r_k) are unaltered. Older lower bounds that were smaller than the corrected ones remain valid conservative bounds. The stated finite-width nonvanishing conclusions continue to hold; no equality between the finite-width and localized values is introduced by this correction.
