# Exact raw-source gap derivatives for pairs 4–5, 5–6 and 6–7 at real s>=160

The rows are the actual defined simple upper mixed crossings in the same protected OLD/ALIGNED parameter intersection with 36 common monomial errors, and U is their unshifted raw source. Keep all primitives and errors fixed while varying s. The three independent strict lower derivative bounds are 143/(1000s²), 31/(800s²), 2/(625s²), respectively. No claim below 160.

The protected raw input bytes are not included; privately supply OLD.json SHA-256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04, ALIGNED.json SHA-256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef. Preserve authenticated exact bytes including trailing LF. Reuse the complete s240 paired proof packets on those same bytes: structural stdout SHA 28f552972527d325028eb6d34d3576eae83c80d037dcaa8ae51e420bccedd7c2 (45), 1da7b4ca71e8a56e9b65807ac390e218eae6a79d42b62aa06656648f8399283c (56), 6bdbdbcb6d47fe5fb4c785133c8d7cb97e3122a5b4830c8bd54a156df514afca (67), then the verified s180 6–7 four exact midpoint replacements. Public fixed-low and axial chart pins are identical to those recorded in the predecessor README: 15919167442e6ebe074949e9b1aca49c270deb8a for 4–5/5–6, 8dacc18b6e4cbec79656008f7b13aa2cd4356022 for 6–7, 48f814dfd11c47401e56006f31d0c5fc4a0899c6 for axial heating and wide continuation.

```sh
set -o pipefail
sha256sum -c SHA256SUMS
node narrow-high.cjs OLD.json ALIGNED.json high 0 1 | cmp - high-0-1.expected.jsonl
node narrow-high.cjs OLD.json ALIGNED.json high 1 32 | cmp - high-1-32.expected.jsonl
node limit67-i33.cjs OLD.json ALIGNED.json | cmp - limit67-i33.expected.jsonl
for a in 0 3 6; do
  b=$((a+3))
  node limit67-other.cjs OLD.json ALIGNED.json "$a" "$b" | cmp - "limit67-other-$a-$b.expected.jsonl"
done
for pair in 45 56 67; do node "arithmetic-$pair.cjs"; done
```

The 6–7 aggregate reuses the previous protected coverage and authenticates exactly ten additional local limiting replacements. The real high chart and endpoint proof are in PROOF-67.md. For 4–5 and 5–6 the same actual high chart applies because y is in the same E=7/800 strip; at y=z-E the high residual is positive since 1.4>1.25+6.171E and 1.4>1.12+7.26E, respectively. At y=z the axial excess <29/320 is below their verified low offsets. Transversality and the pinned pointwise low comparisons apply in that same strip. The signed transfer uses the earlier actual t=0 upper bounds -.373 and -.26; exact recalculated coefficients 7342072767/200000000<36.8 and 141163301381/4000000000<35.4 give the quoted margins. No added low or limiting objective is needed for these two pairs.
