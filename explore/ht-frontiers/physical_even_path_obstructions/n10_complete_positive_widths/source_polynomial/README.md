# Complete positive physical n10 period as an exact degree-seven source polynomial, with a unique fixed-g0=1 zero

Prerequisite: the complete fixed-source positive-axis integration replay (includes the exact original fixed-source raw lattice and verified Gauss–Jacobi nodes). This packet reconstructs every varying-source coefficient from the original signed source and follows the same fully definite positive width axes. No arbitrary-precision floating source samples are used to infer a sign.

Fast rational sign verification (standard Python ≥3.10):
```sh
python source_root_certificate.py --certificate source_small_certificate.json
```

It verifies all eight physical period coefficients and their exact directed analytic/IEEE bounds from the compact dyadic receipts; a unique simple positive root at fixed g0=1 is isolated in (81/5,169/10). It also verifies by exact triangular deshifting and translation that all coefficients of the pure Lambda polynomial at q=19/1000+s are negative, hence all ξ≥19 for any fixed g0>0.

First generate the prerequisite raw lattice and nodes using the [parent replay](../README.md). Full original-source replay (Node ≥18, Python with NumPy, and pinned Gaussian node file from the complete fixed-source packet):
```sh
node source_lattice.cjs check
node source_lattice.cjs spot 1 2 3 4
mkdir -p source-data
for i in 0 1 2 3 4 5 6 7; do
  node source_lattice.cjs slice "$i" "source-data/lambda_slab_$i.json.gz" ../signed_B_grid.json
done
node source_merge.cjs source-data
node source_envelope.cjs source-data
python source_period.py source-data ../jacobi_nodes.json
python source_root_certificate.py --derive-from source-data --certificate source_small_certificate_rebuilt.json
```

Every slab checks every one of its 512 original sampled B_n(ξ=1000) rows against the pinned old lattice; every 64th raw-region sample includes independent b=8 checks as described in proof. Seven b values x eight old values per axis are exact integer interpolation with coefficient degree independently proved. Recombining the eight full signed polynomial source tensors exactly gives the entire originally certified ξ=1000 compact tensor hash. No need to commit intermediate 8 lattice slabs and 8 compact tensors to reproduce.

Coefficient-specific analytic envelopes are computed by exact matched positive Bernstein denominator products. The fixed physical integration's directed center/error proof applies separately to each coefficient with its exact cap; this is essential for the smallest ~10^-30 coefficients. This packet does not say anything about arithmetic nature of the unique zero or the fixed real values. Conventions for universal nonzero phase are exactly those of the complete fixed-source proof.
