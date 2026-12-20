# B68 · Cubic product forests through seven loops

[LLC](../../../sources/LLC_main.tex) lines 3826–3846 and 3941, [benchmark B68](../../literature/MAP.md). All 381 polynomial tree charts, all 870 forest topologies and all 5,856,897 rational coefficients of the published moments agree with a [simultaneous conductance calculation](derivation.md).

Line 3941 cites `Repo`. The tables audited here are those of **`KernelRepo`**, the distinct bibliography entry at lines 5280–5281. The [public table specification](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/product_kernels/README.md) and [14 data objects](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/tree/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/product_kernels/tables) are pinned to `ec86fe6e1cfb36a16fee973d70d6692fa3ca9068`. [tables.py](tables.py) checks each Git blob ID before parsing. This audit concerns scalar diagram kernels. It excludes the separate archive cited as `Repo`, Leibniz tests, fibre contractions and trees with additional internal sources.

| Loops | Trees | Forests | Maximum total jet order | All words | Nonzero | Omitted zeros | Source coefficients |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 6 | 210 | 210 | 0 | 3,210 |
| 2 | 2 | 3 | 4 | 915 | 915 | 0 | 71,317 |
| 3 | 5 | 8 | 3 | 1,852 | 1,847 | 5 | 531,814 |
| 4 | 12 | 23 | 2 | 1,913 | 1,874 | 39 | 1,237,843 |
| 5 | 32 | 65 | 1 | 941 | 875 | 66 | 1,043,554 |
| 6 | 86 | 194 | 0 | 194 | 149 | 45 | 284,385 |
| 7 | 243 | 576 | 0 | 576 | 414 | 162 | 2,684,774 |
| **Total** | **381** | **870** | | **6,601** | **6,284** | **317** | **5,856,897** |

- [charts.py](charts.py) and [log](charts.log) compare 6,033 density and spoke-current polynomials with 120,923 nonzero terms. [global_chart.py](global_chart.py) enumerates unordered pairs of subtrees recursively, forbids identical terminal siblings, then forms multisets of trees. Repeated subtrees at each vertex contribute a factor of two to the automorphism count. Multiplicities of identical trees contribute factorials. Each forest also passes three rational point checks of every current and the signed measure against the unreduced [Kirchhoff minor](network.py).
- [moments.py](moments.py) and [log](moments.log) generate every allowed external derivative assignment from the forest and total order. The calculation uses arbitrary symbolic root sources and $\lambda_A$, with $\lambda_B$ fixed by conservation. It reads no tree coefficients. Exact exponent vectors and reduced rational numbers are compared in bounded blocks through the end of every compressed stream. A forest with $n$ interactions and $k$ roots has $n+k$ spokes, hence $\binom{2(n+k)+d}{d}$ assignments through order $d$.
- [repository.py](repository.py) and [log](repository.log) compare the independent integral with [ForestMoments](../../../code/htk/forest_moments.py) on the same orders plus **all 13,268 first jets** at six and seven loops. Here only $\lambda_A$ remains symbolic. Root $j=0,\ldots,k-1$ has components $(3+j,(j+1)^2+1)$. Across 19,869 words, 17,964 are nonzero with 491,831 coefficients. This comparison reads no table files.
- [ear.py](ear.py) and [log](ear.log) check the [signed ear identity](ear.md) in [canon §7](../../foundations/text/sections/s07_moves.tex) separately. All 12,177 nonzero full-minor identities, 19 passive controls and 100 beta integrals agree.

## Replay

Run in this directory with Python 3.14.3 and `python-flint==0.9.0`. Set `TABLES` to `product_kernels/tables` in the pinned public checkout. Each comparison uses one FLINT thread. Assertions must be enabled.

```sh
set -eo pipefail
python3 -B charts.py "$TABLES" | cmp - charts.log
python3 -B moments.py "$TABLES" | cmp - moments.log
python3 -B ear.py | cmp - ear.log
python3 -B repository.py | cmp - repository.log
```

The first two scripts accept optional loop orders after the directory. The last script loads this checkout's `code/htk` for the comparator. [Conventions](../../../code/htk/CONVENTIONS.md) determine the sign conversion.

| Input | SHA-256 |
|---|---|
| `sources/LLC_main.tex` | `97c470530a1965a7bb1fcf7dfa28e5c02dccf19d1879e459be54775af05032bb` |
| `code/htk/forest_moments.py` | `0c6e83bc286f725676e40577f22c8fa3cfd5e625c20c69ea9ffc84fa15b3bd58` |
| `code/htk/forest_model.py` | `e1074f0201f69667a8d1094c2eeda199122c2ce092e6a975ed8833a300c21f05` |
