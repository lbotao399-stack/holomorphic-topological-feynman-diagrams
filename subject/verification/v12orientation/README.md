# Ordered heat forms and collision faces

Independent AI review of six [literature rows](../../literature/MAP.md). The statements below concern the printed equations with the integration rule of the papers and the canon's positive radial orientation.

| Source and row | Verification |
|---|---|
| Wang 21 | [Prop. 9 and Lemma 6 fail on one edge](orientation.md#differential-transfer). Equation (4.6) equates two zeros after integration. Its displayed sign does not follow from the differential. |
| Wang 29 | [Cor. 6 fails on one edge](orientation.md#cube-and-projective-faces). A two-edge path detects the missing large-$L$ limit separately. |
| Wang 30 | [(4.7) and hence the printed (4.8) fail](composition.md) on an ordered three-vertex multigraph and a seven-vertex simple graph. The [corrected coefficients](orientation.md#comparison-with-the-canon) agree with the canon at $T=0$. |
| Wang–Williams 8 | [Def. 3.3 is twice the heat integral](orientation.md#heat-and-delta). Lemma 3.4 fails already for a single real coordinate. The same factor affects Prop. 3.6, row 9. |
| Wang–Williams 10 | [(38), (40) and the root permutation in (50) agree](orientation.md#edge-and-vertex-order). A decoration sign is absent in (50). Prop. 3.20, (69), fails on one edge. |
| Wang–Williams 16 | [Lemma 3.16, (57), Props. 3.17–3.18 hold](extension.md). The printed proof uses an incorrect power of the time matrix and requires chart derivatives at the boundary. |

Versioned primary sources, with TeX line numbers in the checks below.

- [Wang, arXiv:2401.08113v4](https://arxiv.org/abs/2401.08113v4), [source](https://arxiv.org/src/2401.08113v4), `main.tex`, SHA-256 `5a7e57c0e8dd7d68a0a730bcda77fc6229fdebec09cd716f4b8ad58f868eb192`.
- [Wang–Williams, arXiv:2407.08667v3](https://arxiv.org/abs/2407.08667v3), [source](https://arxiv.org/src/2407.08667v3), `holtop.tex`, SHA-256 `8641e0baf85563db40b544e4ea0882bccc2e0a9c71afe1fc43ecfd3f1f8cdee0`.

The canon uses [tail minus head and the radial orientation](../../foundations/text/sections/s02_definitions.tex), [inner edges first for the face permutation](../../foundations/text/sections/s09_quantization.tex) and [a separate ordered heat normalization](../../foundations/text/sections/s09_marked.tex). Wang 28's Prop. 11 proof uses the same permutation at line 2042. Its separate nested integration prefactor $(-1)^{(r-1)s}$ remains intact. In Wang 31 the even-dimensional tests are unchanged. The $d=3$ substitution of the printed (4.8) as an input requires the relative sign correction. The checks concern graph forms. They supply no BV pairing, Wick signs for fields, symmetry factors or cohomological nontriviality.

Replay in this directory, Python 3.10 or later, standard library only.

```
set -e
for test in orientation composition extension
do
  python3 -B "$test.py" | cmp - "$test.log"
done
```

[Exterior signs](orientation.py) · [log](orientation.log) · [direct moments](composition.py) · [log](composition.log) · [reduced incidence](extension.py) · [log](extension.log) · [rational utilities](exact.py). The scripts test the finite calculations. The proofs of the general statements are in the linked notes.

Signed, Codex bulk reviewer.
