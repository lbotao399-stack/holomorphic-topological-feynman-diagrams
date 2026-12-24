# Exact upper mixed-crossing raw-source derivative: rows 6 and 7

For the shared protected OLD/ALIGNED parameter intersection, with 36 common monomial coefficient errors each in [-10^-9,10^-9], let U_r(s) be the common unshifted raw source of the actual simple physical upper crossing of fixed row r and high row s. For real s>=240, holding all primitive coefficients and errors fixed,
  d(U_6-U_7)/ds > 143/(4000 s^2).
Original physical counts are integers. This is the real continuation of the same physical upper branch. No 6–7 bound below 240, no arbitrary early-pair statement, and no amplitude sign is claimed.

## Inputs and pinned proof dependencies

Use original bytes (including any terminal LF) from [the immutable input commit](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/8dacc18b6e4cbec79656008f7b13aa2cd4356022):
- old.json: certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json, SHA256 9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04.
- aligned.json: certificates/ht-first-eight-s128/high-entry/affine_inputs.json, SHA256 02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef.
- Pointwise same-source fixed-low contrast: certificates/ht-first-eight-s128/r67/check.py, Git blob 05c6a7dfcc79b04f485d9d0ba3cd3cbdc9ad89cc. Its shared detuning strip [0,1/96] contains [0,7/800].

At commit 48f814dfd11c47401e56006f31d0c5fc4a0899c6, in certificates/ht-even-return-quantitative-crossing-separation, convex.py (Git blob 8edbb900016306afa94dc5623654daaba23d434f) and check.py (Git blob a096070b9a00a979a4cbb2b1219d8d561ae42090) give real-t axial heating and initial slope through 1/160. ratio.py (Git blob f009b71bb8f2adaa65f8bb90f85fbc7b245cf3ce) supplies the simple tilted high chart. These are exact predecessor slots, not an appeal to integer crossing order.

## Fast receipt verification

Run from this directory with Node and the inputs above:

```sh
sha256sum -c SHA256SUMS
cat entry_1_of_3.b64 entry_2_of_3.b64 entry_3_of_3.b64 > entry.lzw16.b64
node unpack.cjs entry.lzw16.b64 > entry.jsonl
node verify.cjs old.json aligned.json entry.jsonl low6_receipts.jsonl | cmp - verify_stdout.txt
node arithmetic.cjs
```

The 91,584-byte packed entry stream decodes to 161,434 bytes, 64 JSONL records. This structural verifier regenerates the exact z/half and conditioned A6 geometry, checks every child seam and strict bound field, and joins the low6 curvatures and same-entry limiting margins; it does not reevaluate every interval polynomial. There are 37 direct cells, 16 strict exclusions and 11 A6-midpoint composites with two accepted children each. All 59 active leaves have direct and positive-denominator residual proofs for S(0)<-3/20; the aggregate direct maximum gives S(0)<-43/250.

## Objective regeneration

```sh
node charts.cjs old.json aligned.json wide 0 32
node charts.cjs old.json aligned.json high 0 32
node charts.cjs old.json aligned.json low 0 32
node charts.cjs old.json aligned.json low 32 64
for a in 0 16 32 48; do node low6-replay.cjs old.json aligned.json low6 "$a" "$((a+16))"; done
# Conservative entry batch width 1: no run can require more than one split.
for i in $(seq 0 63); do node entry-replay.cjs old.json aligned.json "$i" "$((i+1))"; done
```

The replay rechecks all actual primitive and error bounds, denominator signs and root faces; parent enclosure nonpasses only justify the exact conditioned midpoint inspection. No parent nonpass is a physical counterexample. The normalized signed algebra gives the rigorous one-sided remainder coefficient 1304342377/40000000, rounded outward to 327/10. Since t=1/s, S(t)<-43/250+(327/10)t<=-143/4000, and dt/ds=-1/s^2 gives the displayed result. See [the complete analytic transfer](PROOF.md).
