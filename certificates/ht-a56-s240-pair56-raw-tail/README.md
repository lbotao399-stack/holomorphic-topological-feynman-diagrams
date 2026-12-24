# Exact upper mixed-crossing derivative: rows 5 and 6

In the protected shared OLD/ALIGNED parameter intersection, with 36 common monomial coefficient errors each in [-10^-9,10^-9], let U_r(s) be the common unshifted raw source at the actual simple physical upper crossing of fixed row r and high row s. For real s>=240, fixing all these primitive data,
  d(U_5-U_6)/ds > 299/(2400 s^2).
Physical row counts are integers; the derivative is on their real continuation. This is neither a gauge derivative nor an amplitude sign. No result below 240 is claimed.

## Immutable inputs and predecessor slots

From commit 8dacc18b6e4cbec79656008f7b13aa2cd4356022, preserve exact original bytes including terminal LF:
- old.json = certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json, SHA256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04.
- aligned.json = certificates/ht-first-eight-s128/high-entry/affine_inputs.json, SHA256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef.

Axial heating and simple high chart: commit 48f814dfd11c47401e56006f31d0c5fc4a0899c6, certificates/ht-even-return-quantitative-crossing-separation/{convex.py,check.py,ratio.py}, git blobs 8edbb900016306afa94dc5623654daaba23d434f, a096070b9a00a979a4cbb2b1219d8d561ae42090, f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce respectively. Fixed-low pointwise comparison: commit 15919167442e6ebe074949e9b1aca49c270deb8a, certificates/ht-even-return-first-six-crossing-order/check.py, blob 044dabf214685a549f0d7ad1b4df4e227fa446ae. Its (5,6) literal tensor uses delta in [0,15/388], containing [0,7/800], and does not depend on high count.

Independently verify the companion exact 6–7 fixed-entry/curvature packet against these same two SHA-pinned files. Its structural verifier stdout SHA256 is 6bdbdbcb6d47fe5fb4c785133c8d7cb97e3122a5b4830c8bd54a156df514afca; save those exact bytes as row6-verified.txt. Reuse only the certified individual row-6 entry offset, slope and strip curvature on the identical protected primitive/error domain. This packet independently verifies the 5–6 joint slope difference and raw gap; the predecessor does not supply those joint bounds. In particular, do not substitute the 6–7 ordering or monotonicity result for any necessary row-6 interval fact.

## Receipt and proof replay

```sh
sha256sum -c SHA256SUMS
cat entry_1_of_3.b64 entry_2_of_3.b64 entry_3_of_3.b64 > entry.lzw16.b64
node unpack.cjs entry.lzw16.b64 > entry.jsonl
node verify.cjs old.json aligned.json entry.jsonl low5_receipts.jsonl row6-verified.txt | cmp - verify_stdout.txt
node arithmetic.cjs
```

The paired 86,340 byte stream decompresses to 151,056 bytes with 64 original receipt rows: 38 direct, 16 exact geometric exclusions, 10 certified midpoint splits (20 active children), and 58 active limiting leaves. The verifier regenerates cell geometry and checks exact bound fields from actual checker receipts. It does not rerun interval polynomial objectives and does not authenticate a row6 witness by content irrespective of provenance: run the companion verifier and, as desired, its objective replay.

Regenerate objectives using Node:
```sh
node charts.cjs old.json aligned.json wide 0 32
node charts.cjs old.json aligned.json high 0 32
node charts.cjs old.json aligned.json low 0 32
node charts.cjs old.json aligned.json low 32 64
for a in 0 16 32 48; do node low5-replay.cjs old.json aligned.json low5 "$a" "$((a+16))"; done
for i in $(seq 0 63); do node entry-replay.cjs old.json aligned.json "$i" "$((i+1))"; done
```
The last loop is deliberately split into individual capped processes. It is a proof replay, not an instruction to assume each unsplit parent passes. The fixed-entry caps at the original 6.17 value are sufficient wherever already checked; new active leaves use the slightly weaker independently propagated cap 6.171. The global analytic inequality is recomputed at 6.171, not copied from the earlier exploratory cap.
