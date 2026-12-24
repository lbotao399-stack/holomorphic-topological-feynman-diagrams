# Exact fixed-entry coverage at the `s=240` tail boundary

This is a standalone replay of the fixed-entry ingredient for the protected raw-source crossing gap between early rows 7 and 8. It is **not** a proof of the infinite-count tail. The exact aggregate covers all 64 original cells: 70 active or independently assembled composite leaves and six explicitly empty leaves cover the interiors of all 256 dyadic quarters exactly once.

The checker pins both public input records, reads the typed receipts, reconstructs the conditional rational geometry, verifies the strict signed guard bounds reported in the applicable active or composite leaves, and rejects gap, overlap, and fake empty/active classifications. It does not regenerate the originating root objective receipt solves. The limiting `t=0` atlas and exact all-tail chart dependencies are separate; see [the dependency map](DEPENDENCIES.md).

## Replay

Run from this directory with a current Node.js and standard shell tools:

```sh
curl -fsSL 'https://raw.githubusercontent.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-even-return-shared-exterior-threshold-drift/axis_exterior_portable.json' > OLD.json
curl -fsSL 'https://raw.githubusercontent.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/8dacc18b6e4cbec79656008f7b13aa2cd4356022/certificates/ht-first-eight-s128/high-entry/affine_inputs.json' > ALIGNED.json
sha256sum -c REPLAY_SHA256SUMS
cat receipt-part-{1,2,3,4,5,6,7}.b64 | node packed.cjs OLD.json ALIGNED.json > replay.jsonl
sha256sum replay.jsonl
tail -1 replay.jsonl
```

The base64 parts are contiguous fragments of an ASCII dictionary encoding of the original typed JSONL, not separate payloads. The output SHA-256 is `40ab63add26c5f57be914b16c99dda6df4c6b178a7ece1b085fe43aaa89fe35c`. The final output is:

```json
{"coverage":"256 dyadic interior quarters","active":70,"empty":6}
```
