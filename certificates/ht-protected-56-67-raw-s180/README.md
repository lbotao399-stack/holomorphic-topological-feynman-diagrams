# Protected 6–7 and 5–6 raw-gap derivatives for real s>=180

For a fixed common protected primitive and monomial-error tuple, on the true simple upper mixed crossings, d(U_6-U_7)/ds>7/(1250s²) and d(U_5-U_6)/ds>61/(900s²) for real s>=180. U is the unshifted common raw source, not an amplitude or reciprocal gauge.

Protected raw inputs are not bundled. Supply the original bytes privately:
- OLD.json SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04
- ALIGNED.json SHA-256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef

Replay the earlier pair67 and pair56 exact fixed-entry/curvature/limit packages with these same bytes; structural stdout SHA-256 6bdbdbcb6d47fe5fb4c785133c8d7cb97e3122a5b4830c8bd54a156df514afca and 1da7b4ca71e8a56e9b65807ac390e218eae6a79d42b62aa06656648f8399283c. Their shared parameter maps, root jets and low strip E=7/800 are unchanged. The row67 package's four original limiting leaves i16,18,20,22 are the only replacements at the sharper threshold. Each replacement independently authenticates the prior parent's exact directed numerator before one exact coherent midpoint A6 split; all other ancestors are already strict at −.2. Verify the typed output and exact midpoint seams; the aggregate gives 63 active leaves and 16 geometric exclusions. Pair56 does not require any new limiting split.

Public axial and high chart derivation at 48f814dfd11c47401e56006f31d0c5fc4a0899c6 (convex.py blob 8edbb900016306afa94dc5623654daaba23d434f, check.py a096070b9a00a979a4cbb2b1219d8d561ae42090, ratio.py f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce). Pointwise fixed-low contrasts: 8dacc18b6e4cbec79656008f7b13aa2cd4356022, certificates/ht-first-eight-s128/r67/check.py blob 05c6a7dfcc79b04f485d9d0ba3cd3cbdc9ad89cc; 15919167442e6ebe074949e9b1aca49c270deb8a, certificates/ht-even-return-first-six-crossing-order/check.py blob 044dabf214685a549f0d7ad1b4df4e227fa446ae in actual (5,6) slot. Both include the actual E strip.

```sh
set -o pipefail
sha256sum -c SHA256SUMS
node --max-old-space-size=384 narrow-high.cjs OLD.json ALIGNED.json high 0 32 | cmp - narrow-high.expected.jsonl
for i in 16 18 20 22; do
  node --max-old-space-size=384 "limit-i$i.cjs" OLD.json ALIGNED.json | cmp - "limit-i$i.expected.jsonl"
done
node arithmetic-67.cjs
node arithmetic-56.cjs
```

The widened high chart at t<=1/180 explicitly uses e<=.109. The high branch actually lies within it by axial plus previously certified wide slope, independently of the stronger desired estimates. For 5–6, at y=z the old axial excess <=29/(2*180)<.81 and at y=z-E, high-minus-low >180E-1.12-7.26E>0; its derivative -1/t-k+ell is strictly negative. Pointwise low contrast gives true crossing ordering independently of high-count interpolation. The 5–6 scalar check recomputes the signed remainder 138050053773/4000000000<34.6, with S56(0)<-.26, giving S56(t)<-61/900. The 6–7 proof and endpoints are in PROOF-67.md. These are not proofs below 180 or for unlisted pairs.
