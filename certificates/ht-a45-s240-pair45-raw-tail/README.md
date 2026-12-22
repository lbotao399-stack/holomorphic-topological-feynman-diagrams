# Exact raw-source gap derivative for early rows 4 and 5

For the exact protected common primitive/error family, and for real high row count s>=240, d(U_4-U_5)/ds > 2761/(12000 s^2), where U_r is the common unshifted raw source at the simple physical upper crossing of fixed row r and high row s. The derivative holds all common primitives and the 36 shared monomial errors fixed. No statement is made for s<240.

Supply the two independently authenticated original inputs privately, without copying raw inputs into this package. OLD SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04; ALIGNED SHA-256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef. Preserve byte-exact files including terminal LF. Separately replay the companion 5–6 verifier on exactly the same inputs; only its uniformly proved individual row-5 entry offset, slope and curvature are reused. Its stdout SHA256 must be 1da7b4ca71e8a56e9b65807ac390e218eae6a79d42b62aa06656648f8399283c. No raw input bytes are included.

Published mathematical predecessors: 48f814dfd11c47401e56006f31d0c5fc4a0899c6, quantitative crossing separation convex.py (blob 8edbb900016306afa94dc5623654daaba23d434f) and check.py (a096070b9a00a979a4cbb2b1219d8d561ae42090), ratio.py (f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce); 15919167442e6ebe074949e9b1aca49c270deb8a, certificates/ht-even-return-first-six-crossing-order/check.py (044dabf214685a549f0d7ad1b4df4e227fa446ae): pointwise 4–5 comparison at fixed low counts, detuning [0,15/388] contains E=7/800.

```sh
sha256sum -c SHA256SUMS
cat entry_1_of_3.b64 entry_2_of_3.b64 entry_3_of_3.b64 > entry.lzw16.b64
node unpack.cjs entry.lzw16.b64 > entry.jsonl
node verify.cjs OLD.json ALIGNED.json entry.jsonl low4_receipts.jsonl row5-verified.txt | cmp - verify_stdout.txt
node arithmetic.cjs
```
The 77,844 byte packed stream decodes to 134,841 bytes and 64 records: 43 direct, 16 exact geometry exclusions, five certified midpoint splits, 53 active limiting leaves. Receipt verifier checks original geometry, seam, all signed bound fields and row5 witness bytes; it does not rerun every interval polynomial. Regeneration separately:
```sh
node charts.cjs OLD.json ALIGNED.json wide 0 32
node charts.cjs OLD.json ALIGNED.json high 0 32
node charts.cjs OLD.json ALIGNED.json low 0 32
node charts.cjs OLD.json ALIGNED.json low 32 64
for a in 0 16 32 48; do node low4-replay.cjs OLD.json ALIGNED.json low4 "$a" "$((a+16))"; done
for i in $(seq 0 63); do node entry-replay.cjs OLD.json ALIGNED.json "$i" "$((i+1))"; done
```
