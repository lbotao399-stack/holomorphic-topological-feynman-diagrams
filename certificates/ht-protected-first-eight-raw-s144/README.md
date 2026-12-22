# Exact all-seven protected raw-source monotonicity for real s>=144

On the protected common primitive/error family with actual simple upper crossings and unshifted common raw sources, all adjacent gaps have d(U_r-U_(r+1))/ds>1/(18647s²), r=1,…,7. The modest improvement over 1/19000 uses only the exact numerator already in the immutable 7–8 finite certificate; it does not lower the count threshold.

Privately provide original OLD.json and ALIGNED.json with SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04 and 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef. Raw inputs are not bundled. Preserve terminal LF. Reuse the previously verified pair entry, t=0 and low proofs from s>=240 and the 6–7 limiting replacements from the combined s180 and s160 packages; each new 6–7 repair authenticates exactly the required existing limiting leaf. Exact earlier input/structure hash pointers and physical normalization are unchanged.

Public immutable pins: axial predecessor 48f814dfd11c47401e56006f31d0c5fc4a0899c6 (convex.py Git blob 8edbb900016306afa94dc5623654daaba23d434f, ratio.py f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce); low 3–4/4–5/5–6 pointwise comparison 15919167442e6ebe074949e9b1aca49c270deb8a/check.py blob 044dabf214685a549f0d7ad1b4df4e227fa446ae and 6–7 pointwise at 8dacc18b6e4cbec79656008f7b13aa2cd4356022/r67/check.py blob 05c6a7dfcc79b04f485d9d0ba3cd3cbdc9ad89cc. Finite 7–8 [128,240] at 9842a664b6ac711c162e0a89c09cf74423ee0c14 (README blob 57b9f2b609138b91b777fbaa93fede5c2ef39dfe, checker blob 6722c3e55e5bcb7e0abd967869f396ec1b278d9c); matching tail e6f4d7f2b7537216c11ac9e1d1423ca8a5dc3fa5. The new below-160 axial proof is in this package: it localizes the old exact method on four closed panels, without extrapolating the original cutoff.

```sh
set -o pipefail
sha256sum -c SHA256SUMS
for i in 0 1 2 3; do python3 -B axial.py 1/1000000000 ALIGNED.json "$i" | cmp - "axial-$i.expected.txt"; done
node high-E875.cjs OLD.json ALIGNED.json high 0 32 | cmp - high-E875.expected.jsonl
node high-E140.cjs OLD.json ALIGNED.json high 0 32 | cmp - high-E140.expected.jsonl
for a in 0 16 32 48; do
  b=$((a+16))
  node low12-E140.cjs OLD.json ALIGNED.json low12 "$a" "$b" | cmp - "low12-E140-$a-$b.expected.jsonl"
  node low3-E125.cjs OLD.json ALIGNED.json low23 "$a" "$b" | cmp - "low3-E125-$a-$b.expected.jsonl"
  node low5-E100.cjs OLD.json ALIGNED.json low45 "$a" "$b" | cmp - "low5-E100-$a-$b.expected.jsonl"
done
for i in 0 1 2; do node t0-pilot.cjs OLD.json ALIGNED.json "$i" "$((i+1))" | cmp - "t0-pilot-$i.expected.jsonl"; done
for a in 0 3 6 9 12; do b=$((a+3)); node t0-remaining.cjs OLD.json ALIGNED.json "$a" "$b" | cmp - "t0-remaining-$a-$b.expected.jsonl"; done
for pair in 12 23 34 45 56 67; do node "arithmetic-$pair.cjs"; done
node arithmetic-uniform.cjs
```

The root checks are fresh interval objectives. The paired predecessor proof packets supply the already verified shared entry and curvature facts not altered by the declared E radii. The limit atlas after replacements has 91 active and 16 exact geometry exclusions. See PROOF.md for the branch/direct-chart joins and individual margins. No lower threshold or gauge/amplitude statement.
