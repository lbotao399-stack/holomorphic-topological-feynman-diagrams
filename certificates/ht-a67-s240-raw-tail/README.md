# Protected 7–8 raw crossing-gap derivative for all real counts from 240

Hold one common admissible primitive and one common 36-direction monomial-error tuple fixed. If \(U_r(s)\) is the original unshifted common source at the physical upper crossing of fixed row \(r\) with the continued high row \(s\), then
\[
\frac{d}{ds}\bigl[U_7(s)-U_8(s)\bigr]>\frac{1}{1000s^2}\quad(s\ge240).
\]
The real count is the specified polynomial continuation. Together with the [finite-slab certificate](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/9842a664), the weaker rate \(1/(19000s^2)\) therefore holds throughout \(s\ge128\). This is not just ordering and not a derivative for either source separately. The [branch bootstrap and signed transfer](PROOF.md) explain how the chart and limiting margin imply it.

## Reproduce the certificates

Run from this directory with Node.js and Python 3:
```sh
curl -fsSL 'https://raw.githubusercontent.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json' > old.json
curl -fsSL 'https://raw.githubusercontent.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-first-eight-s128/high-entry/affine_inputs.json' > aligned.json
sha256sum -c SHA256SUMS
cat ../ht-a67-s240-fixed-entry-cover/receipt-part-{1,2,3,4,5,6,7}.b64 > fixed.b64
cat paired-part-{1,2,3,4,5,6,7,8}.b64 > paired.b64
node unpack-paired.cjs paired.b64 > paired.jsonl
node paired-verify.cjs old.json aligned.json verify paired.jsonl < fixed.b64 > verify.log
tail -1 verify.log
node charts.cjs old.json aligned.json wide 0 32 > wide.log
node charts.cjs old.json aligned.json high 0 32 > high.log
node charts.cjs old.json aligned.json low 0 32 > low-left.log
node charts.cjs old.json aligned.json low 32 64 > low-right.log
python check-transfer.py
```

Aggregate result: `{"type":"hybridCoverage","paired":67,"required":67,"missing":[]}`. The verifier rebuilds the fixed masks and the exact 96-node limiting partition, checks six strict geometric exclusions and 23 product margins, and authenticates the 67 typed paired results. The whole aggregate log SHA-256 is `7b52da81cee3997e2b5d7d8121712fef488521f8c4b83b242fa6342d16b8ab96`. The chart outputs, in order above, have hashes `7d57dc07553b4a8607a05a28981b86c5e7896b6b304cf08a75bf1a01a789fcc9`, `3178b1be3c3fb8abfd58f1d2efe2fefcb1fe64521a32a2b9f16caa1f170b5f41`, `72816aa30349e9ee880fbe61128de35904bcf17bbd824ea756219e99ae29dc04`, and `ddaa8308ac1ded2419a9b0585da09580458d9676588dce04b98d960c2e6b6b5a`.

To **recompute** rather than authenticate the paired objectives, run `node paired-objectives.cjs old.json aligned.json proveRepair START STOP < fixed.b64` for these half-open ranges: `0:8 8:10 10:18 18:26 26:28 28:30 30:38 38:46 46:54 54:62 62:67`. Keep the unique successful `hybridPaired` or `hybridPairedRepair` record per ordinal and exclude `nonpass` starting records when a separately typed repair passes. Join the successful JSON records by LF with no trailing newline. The regenerated 67 records give the same aggregate verdict and log hash as the distributed evidence; the latter preserves the original independently run pilot form at ordinal 48. The checks require no private source data or absolute paths.
