# Exact adjacent raw-source derivatives for real high s>=180

On the same protected common primitive/error family, with actual simple upper crossings and the unshifted common raw-source convention, every first-eight adjacent gap has derivative >1/(19000 s²). This package does not assert a gauge-gap or amplitude theorem, an all-seven result below 180, or anything about other families.

## Input and predecessor checks

No protected raw input bytes are distributed. Privately supply exact OLD.json (SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04) and ALIGNED.json (SHA-256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef), preserving final LF. Archived source origins are the restricted aligned public predecessors described in the pair packets; the staged pack includes their hashes, not original input bytes.

- Wide high and axial predecessors are pinned at 48f814dfd11c47401e56006f31d0c5fc4a0899c6; quantitative-crossing-separation convex.py/check.py/ratio.py git blobs 8edbb900016306afa94dc5623654daaba23d434f, a096070b9a00a979a4cbb2b1219d8d561ae42090, f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce.
- For 3–4,4–5,5–6 use the pointwise fixed-low polynomial comparisons at 15919167442e6ebe074949e9b1aca49c270deb8a, certificates/ht-even-return-first-six-crossing-order/check.py blob 044dabf214685a549f0d7ad1b4df4e227fa446ae. For 6–7 use 8dacc18b6e4cbec79656008f7b13aa2cd4356022, certificates/ht-first-eight-s128/r67/check.py blob 05c6a7dfcc79b04f485d9d0ba3cd3cbdc9ad89cc. For 1–2 and 2–3 use their independently verified shared lower entry gap and strip slope bounds; no integer-order interpolation.
- Pair 7–8 finite [128,240] immutable commit 9842a664b6ac711c162e0a89c09cf74423ee0c14, directory certificates/ht-protected-first-eight-7-8-raw-gap-derivative; tail linkage commit e6f4d7f2b7537216c11ac9e1d1423ca8a5dc3fa5. The existing strict lower 1/(19000s²) holds from 128 for that pair, so the new s=200 high strip is not a substitute for the finite slab proof.
- The six transfers reuse the corresponding complete protected pair entry and t=0 receipts proved for s>=240: their entry/limiting facts do not depend on high count. Structural stdout SHA-256 (actual replay still required): 12 fa4a9e416396aa95569a89c34d8306e13a33a00c13797f9f6d134a1b989d7a35; 23 650417c69f27ad898b5119189c4b05fcfe3d906eb54481181e4f83e9725dfa1c; 34 b53e135597f6f077e5e34714d5cdfdd0d7c306b3ff5728de7e0ac95b363479b5; 45 28f552972527d325028eb6d34d3576eae83c80d037dcaa8ae51e420bccedd7c2; 56 1da7b4ca71e8a56e9b65807ac390e218eae6a79d42b62aa06656648f8399283c; 67 6bdbdbcb6d47fe5fb4c785133c8d7cb97e3122a5b4830c8bd54a156df514afca. In addition, the 6–7 limiting cover has four exact midpoint A6 replacements, and rows 1–3 require the enlarged low curvature charts declared below.


## Fresh exact cold replays

```sh
set -o pipefail
sha256sum -c SHA256SUMS
node --max-old-space-size=384 high-E875.cjs OLD.json ALIGNED.json high 0 32 | cmp - high-E875.expected.jsonl
node --max-old-space-size=384 high-E115.cjs OLD.json ALIGNED.json high 0 32 | cmp - high-E115.expected.jsonl
for a in 0 16 32 48; do
  b=$((a+16))
  node --max-old-space-size=384 low12-E115.cjs OLD.json ALIGNED.json low12 "$a" "$b" | cmp - "low12-E115-$a-$b.expected.jsonl"
  node --max-old-space-size=384 low3-E100.cjs OLD.json ALIGNED.json low3 "$a" "$b" | cmp - "low3-E100-$a-$b.expected.jsonl"
done
for i in 16 18 20 22; do
  node --max-old-space-size=384 "limit67-i$i.cjs" OLD.json ALIGNED.json | cmp - "limit67-i$i.expected.jsonl"
done
for pair in 12 23 34 45 56 67; do node "arithmetic-$pair.cjs"; done
```

All two high charts are direct checks at t<=1/180. E875=7/800 with high increment radius .109 serves 3–4 through 6–7; E115=23/2000 with radius .118 serves 1–2 and contains the E100=.01 domain for 2–3. Reuse only exact aligned row2 on E115 restricted to E100 for 2–3, together with the new E100 row3 result. The four limiting replacements refine four original A6 intervals exactly; pair 6–7's 63 active/16 excluded resulting cover is audited in aggregate67.json. The older pair 7–8 finite-and-tail proof suffices on our whole range and is not replaced by this package. See PROOF.md for actual real-branch joins, unchanged same-tuple conventions, and exact final margins.
