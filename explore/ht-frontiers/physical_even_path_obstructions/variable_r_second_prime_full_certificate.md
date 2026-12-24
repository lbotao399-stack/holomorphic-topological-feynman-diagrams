# Independent second-prime check of the all-even physical compact class

The [all-even theorem](variable_r_compact_arithmetic_certificate_proof.md) already follows from the first good prime. Here all 72 actual normalized signed source rows were independently generated at the second prime 1000033. The original 63-column compact test has unit minor 755592 on z=1,…,63, and all nine heldout rows agree. The separate denominator-cleared basis has unit minor 461256. The ascending compact polynomials are
```
[627570,220555,731308,294098,28987,40101,997650,857011]
[776360,60943,274573,779647,803038,795083,511418,756286]
```
Their gcd is 1 in the prime field, and the separate Python check scans every field residue and finds no simultaneous zero. The r=0 class and the seven roots of the clearing polynomial are evaluated directly in the polynomial gauge with no invalid normalization division. The r=1 exact field class and every one of the original 47 old r=1 source rows match their independent ten-loop normalization.

The root cold audit reran the complete independent static solve, source rows z=16,63,72 for all eight reference counts, the direct Gram pole-support determinant calculation, and two full original r=2 Gaussian source anchors. The latter use four actual two-edge paths and exact 12×12 Gaussian contractions, before compact return or old-axis residue elimination; two raw and graph-reduced values agree with the separately evaluated grouped bridge. This is a functional check of the signs, mark/current factors, and normalization, not a claim of fully definite w arithmetic.

## Reproduce

```sh
python variable_r_independent_compact_check.py variable_r_actual_rows_p1000033.json
node variable_r_compact_solver_both_primes.cjs variable_r_actual_rows_p1000033.json
python variable_r_old_compact_pole_support_independent.py
python variable_r_direct_r2_physical_source_p2_anchor.py
node variable_r_direct_r2_grouped_p2_bridge.cjs 1000033
CHECK=1 node variable_r_grouped_rows_p1000033_with_r1_anchor.cjs 1000033 1 36
CHECK=1 node variable_r_grouped_rows_p1000033_with_r1_anchor.cjs 1000033 37 72
```

Combine the last two JSON-lines outputs under the keys p=1000033 and rows. Timings are receipts, not part of the mathematical coordinate comparison. See the [immutable rows](variable_r_actual_rows_p1000033.json) and [exact paired receipts](variable_r_no_exceptions_p1000033_receipt.json).