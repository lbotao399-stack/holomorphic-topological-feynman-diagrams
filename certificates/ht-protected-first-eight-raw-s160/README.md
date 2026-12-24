# Exact all seven raw-source derivatives for real high s >= 160

For the same protected shared coefficient/error family and physical simple upper crossings, all adjacent raw-source gaps U_r-U_(r+1) have strict derivative >1/(19000s²). This is not a gauge-gap or amplitude result and no s<160 claim is made.

## Input and predecessor checks

No protected raw input bytes are distributed. Privately supply exact OLD.json (SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04) and ALIGNED.json (SHA-256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef), preserving final LF. Archived source origins are the restricted aligned public predecessors described in the pair packets; the staged pack includes their hashes, not original input bytes.

- Wide high and axial predecessors are pinned at 48f814dfd11c47401e56006f31d0c5fc4a0899c6; quantitative-crossing-separation convex.py/check.py/ratio.py git blobs 8edbb900016306afa94dc5623654daaba23d434f, a096070b9a00a979a4cbb2b1219d8d561ae42090, f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce.
- For 3–4,4–5,5–6 use the pointwise fixed-low polynomial comparisons at 15919167442e6ebe074949e9b1aca49c270deb8a, certificates/ht-even-return-first-six-crossing-order/check.py blob 044dabf214685a549f0d7ad1b4df4e227fa446ae. For 6–7 use 8dacc18b6e4cbec79656008f7b13aa2cd4356022, certificates/ht-first-eight-s128/r67/check.py blob 05c6a7dfcc79b04f485d9d0ba3cd3cbdc9ad89cc. For 1–2 and 2–3 use their independently verified shared lower entry gap and strip slope bounds; no integer-order interpolation.
- Pair 7–8 finite [128,240] immutable commit 9842a664b6ac711c162e0a89c09cf74423ee0c14, directory certificates/ht-protected-first-eight-7-8-raw-gap-derivative; tail linkage commit e6f4d7f2b7537216c11ac9e1d1423ca8a5dc3fa5. The existing strict lower 1/(19000s²) holds from 128 for that pair, so the new s=200 high strip is not a substitute for the finite slab proof.
- The six transfers reuse the corresponding complete protected pair entry and t=0 receipts proved for s>=240: their entry/limiting facts do not depend on high count. Structural stdout SHA-256 (actual replay still required): 12 fa4a9e416396aa95569a89c34d8306e13a33a00c13797f9f6d134a1b989d7a35; 23 650417c69f27ad898b5119189c4b05fcfe3d906eb54481181e4f83e9725dfa1c; 34 b53e135597f6f077e5e34714d5cdfdd0d7c306b3ff5728de7e0ac95b363479b5; 45 28f552972527d325028eb6d34d3576eae83c80d037dcaa8ae51e420bccedd7c2; 56 1da7b4ca71e8a56e9b65807ac390e218eae6a79d42b62aa06656648f8399283c; 67 6bdbdbcb6d47fe5fb4c785133c8d7cb97e3122a5b4830c8bd54a156df514afca. In addition, the 6–7 limiting cover has four exact midpoint A6 replacements at s180 and ten further exact midpoint replacements at s160, and rows 1–4 require the enlarged low curvature charts declared below.



## Cold reconstruction

```sh
set -o pipefail
sha256sum -c SHA256SUMS
node --max-old-space-size=384 high-E875.cjs OLD.json ALIGNED.json high 0 1 | cmp - high-E875-0-1.expected.jsonl
node --max-old-space-size=384 high-E875.cjs OLD.json ALIGNED.json high 1 32 | cmp - high-E875-1-32.expected.jsonl
node --max-old-space-size=384 high-E125.cjs OLD.json ALIGNED.json high 0 32 | cmp - high-E125.expected.jsonl
for a in 0 16 32 48; do
  b=$((a+16))
  node --max-old-space-size=384 low12-E125.cjs OLD.json ALIGNED.json low12 "$a" "$b" | cmp - "low12-E125-$a-$b.expected.jsonl"
  node --max-old-space-size=384 low34-E115.cjs OLD.json ALIGNED.json low34 "$a" "$b" | cmp - "low34-E115-$a-$b.expected.jsonl"
done
# Recover the four s180 limiting replacements before the ten s160 replacements:
for i in 16 18 20 22; do
  node limit67-180-i$i.cjs OLD.json ALIGNED.json | cmp - "limit67-180-i$i.expected.jsonl"
done
node limit67-160-i33.cjs OLD.json ALIGNED.json | cmp - limit67-160-i33.expected.jsonl
for a in 0 3 6; do
  b=$((a+3))
  node limit67-160-other.cjs OLD.json ALIGNED.json "$a" "$b" | cmp - "limit67-160-other-$a-$b.expected.jsonl"
done
for pair in 12 23 34 45 56 67; do node "arithmetic-$pair.cjs"; done
```

Only the 6–7 limiting proof needs the extra exact paired refinements; the ten new child partitions and 73-active/16-excluded resulting typed cover are in aggregate67.json. All curvature checks are for actual physical shifted-height enclosures and include strict slope and denominator guards. High charts have distinct strips E875 and E125 at the same exact t-axis cap 1/160. Use only declared chart memberships in PROOF.md. Raw data files are not distributed in this package.
