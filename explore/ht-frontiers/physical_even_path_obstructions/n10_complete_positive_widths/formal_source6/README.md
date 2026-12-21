# Isolated all-even limiting degree-six source coefficient

Formal r=0 is **not** a physical graph calculation. This checker extracts S6(0) of the already proved affine r-coefficient from actual original no-mixed r=1 matching data with the correct Q=-F parity. Its difference from independently checked r1 gives leading homogeneous pure source degree-six coefficient, not the whole limiting source polynomial.

Fast exact rational comparison:
```sh
python source6_compare.py --pure-r1 ../source_polynomial/pure_lambda_small_certificate.json
```

Full exact original graph reconstruction (relative example with original source raw and pure coefficient audit directory supplied):
```sh
node source6_lattice.cjs check
for i in 0 1 2 3 4 5 6 7; do node source6_lattice.cjs slice "$i" "slab_$i.json"; done
node source6_merge.cjs . ../source_polynomial/source-data
node source6_envelope.cjs .
python source6_period.py . ../jacobi_nodes.json
python source6_compare.py --pure-r1 ../source_polynomial/pure_lambda_small_certificate.json
```
The old lattice uses exactly b=1,2 per node with deterministic b=3 and independent compact-half normalization checks. The merge argument's prior produced source lattice/raw signed controls are used only as three **independent normalization checks** of the actual r1 complete degree-six coefficient, not to compute the formal r0 coefficient. The matched absolute envelope and certified fixed-source Gauss/Jacobi scripts establish the actual fully definite isolated master integral and its exact finite comparison. Typical round near seconds to a few minutes (two worker slices optional); no multi-r source lattice.


The [formal coefficient proof](definite_all_even_next_leading_source_s6_isolated_master.md) gives the signed (r=0) coefficient extraction, raw/scaled units and exact Vieta scope. A separate cold run regenerated all eight raw slabs, the source-power comparison at the prior physical anchors, the matched envelope, the signed tensor quotient, and the exact receipt byte for byte.
