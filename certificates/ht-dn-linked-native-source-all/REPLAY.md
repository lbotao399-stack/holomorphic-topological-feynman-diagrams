# Replay and dependency map

Save the seven executable blocks from [COMPACT_REPLAY.md](COMPACT_REPLAY.md) and [PROJECTIVE_REPLAY.md](PROJECTIVE_REPLAY.md) under the displayed filenames alongside this file. This recreates the native finite certificates; the analytic positive margins and omitted-tail lemmas are not consequences of the finite signs.

Run on Linux with Python 3, GMP (as libgmp.so.10), and GNU timeout/sha256sum. Run one process at a time; each Python verifier has a 384 MiB address-space limit. The fixed-source middle verifier also caps CPU at 95/100 seconds. Use the supplied wall caps and retain a timeout as a resource result, not a sign result. All subprocesses must exit zero and print their expected mathematical marker. Times and measured RSS are not deterministic and should not be compared by byte hash across reruns.

## Reused repository artifacts

- Exact code dependency: `certificates/ht-dn-linked-native-source-fifty-six-to-sixty-four/{base.py,oldbase.py,check.py}`, hashed by the launcher below. `check.py` is executed only by the narrow first slab. The remaining programs use `base.modes_bern` as an old exact Fraction API and signed authentication anchor; `base.py` imports `oldbase.py`.
- Lower source theorem: same directory's `README.md`, linked to `certificates/ht-dn-linked-native-source-forty-to-fifty-six/README.md` and its earlier compact chain. Explicit source-near-zero anchor: `certificates/ht-dn-linked-half-to-one/ANALYTIC_SMALL_SOURCE.md`.
- Native positivity and normalization: `certificates/ht-dn-analytic-positive-deficit-all-native-modes/{README.md,ht-dn-native-exact-Catalan-generator.md,ht-dn-native-all-mode-positive-density.md,NATIVE_MELLIN_DECONVOLUTION.md,ht-dn-Poisson-linked-fixed-source-mixture.md}`.
- Transfer and general positive Gamma/Laplace machinery: `certificates/ht-dn-linked-eventual-native-curvature/{TP3-TRANSFER.md,NATIVE-CRITERION.md,POSITIVE-LAPLACE-SOURCE.md,BESSEL_REFERENCE_CONSTANTS.md}`. These names were verified against the PR changed-file inventory. Their previously published **large source thresholds alone do not give the floor-112 or floor-200 results**.
- Bundle a local `ANALYTIC-SEAMS.md` (three source cases, including the sharpened 86–112 edge constants) and `ANALYTIC-TAILS.md` (modal grouped coefficient guard and all chart cutoff constants). Include supporting two-count coupling, centered means, and compensated right derivative lemma wherever not already present in exactly this strength. A README link to a broad old source theorem is not a substitute for these sharper dependencies. The compact and projective script bundles are separate from these mathematical documents.

## Cold receipt inventory

Compact warm/author and cold calculations both reached 86, independently replaying the one reused shape panel before the rest of the affected slab. Exact cold times for the standard six compact runs in order are 25.39, 34.47, 38.34, 45.85, 52.40, 54.62 seconds; the initial narrow witness had 13 visits and terminal strict leaves (1 V+, 8 C−). The K12 dependency had one physical C− leaf; the local-join pass was 27.88 seconds with 22 visits. The standard six each had 18 visits, one V+, eight C− and one same-run known right chart.

All 6 floor-86 finite projective, all 17 floor-112 finite projective, and all 16 floor-200 finite projective charts also passed the separate cold replays. Each covered one entire exact rectangle in one accepted Bernstein leaf, with all native modes authenticated and directed source/product anchors checked. In the floor-112 replay only the final 6 use the literal CLI token `right`: this selects the checked restriction `[196/625,1]`, never the wider original unresolved domain. At floor 86 the restriction `[1849/3136,1]` is always active. At floor 200 there is no restriction. Source-power constants are deliberately different in the three scripts.

The seven Python modules in this package were ported from the frozen exact checker by changing the absolute input location to the sibling repository path. The floor-86 module additionally replaces its fixed chart configuration with a five-argument chart line. Those are portability changes, not independent new mathematical evidence. The original cold logs remain the audit evidence; run CI on the portable assembly before claiming the new launcher itself was replayed.

## Sequential launcher: `replay.sh`

```bash
#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
archive='../ht-dn-linked-native-source-fifty-six-to-sixty-four'
(
 cd "$archive"
 sha256sum -c <<'SUMS'
97b3046e40f4c893ca056d9a7afcbc3cbb4318e26943aa4086a5e88921371f04  base.py
3ae69c2e1d3efda3c937d749d888b1c01e6e4e0ee597b1754a7f71eaf42baf13  oldbase.py
65b7befd2de1b8317b3808d87176ede4e3b1cea06e654089f3316aacbb43ef49  check.py
SUMS
)
out=$(mktemp -d)
printf 'Fresh logs: %s\n' "$out"
run() {
 local key="$1" secs="$2" marker="$3"
 shift 3
 if timeout -k 1 "$secs" python3 -u "$@" >"$out/$key.log" 2>&1; then :
 else
  local rc=$?
  cat "$out/$key.log" >&2
  return "$rc"
 fi
 grep -F "$marker" "$out/$key.log"
}
run compact-0 140 'PASS_MINIMAL_COMPACT_GAP_AUDIT 64 4097/64' compact-minimal.py
run compact-1 140 'PASS_COMPACT_CORRELATED_PILOT 4097/64 257/4' compact-known-panel.py
run compact-2 140 'PASS_COMPACT_FULL_SLAB_WITH_KNOWN_PANEL 4097/64 257/4' compact-local-join.py
run compact-3 140 'PASS_COMPACT_FULL_SLAB 257/4 66' compact.py 257/4 66 117 47 16
run compact-4 140 'PASS_COMPACT_FULL_SLAB 66 70' compact.py 66 70 122 49 24
run compact-5 140 'PASS_COMPACT_FULL_SLAB 70 74' compact.py 70 74 129 50 24
run compact-6 140 'PASS_COMPACT_FULL_SLAB 74 78' compact.py 74 78 136 52 24
run compact-7 140 'PASS_COMPACT_FULL_SLAB 78 82' compact.py 78 82 143 54 24
run compact-8 140 'PASS_COMPACT_FULL_SLAB 82 86' compact.py 82 86 150 55 24
run projective86-1 105 'PASS_PROJECTIVE_NATIVE 158 318 visits 1 leaves 1' projective86.py 158 4 5 3 80
run projective86-2 105 'PASS_PROJECTIVE_NATIVE 147 296 visits 1 leaves 1' projective86.py 147 77 100 6 77
run projective86-3 105 'PASS_PROJECTIVE_NATIVE 137 276 visits 1 leaves 1' projective86.py 137 71 100 17 142
run projective86-4 105 'PASS_PROJECTIVE_NATIVE 137 276 visits 1 leaves 1' projective86.py 137 5 8 2 5
run projective86-5 105 'PASS_PROJECTIVE_NATIVE 132 266 visits 1 leaves 1' projective86.py 132 3 8 7 15
run projective86-6 105 'PASS_PROJECTIVE_NATIVE 135 272 visits 1 leaves 1' projective86.py 135 1 5 63 64
run projective112-1 120 'PASS_PROJECTIVE_NATIVE 153 308 visits 1 leaves 1' projective112.py 153 37 50 3 74
run projective112-2 120 'PASS_PROJECTIVE_NATIVE 143 288 visits 1 leaves 1' projective112.py 143 71 100 4 71
run projective112-3 120 'PASS_PROJECTIVE_NATIVE 133 268 visits 1 leaves 1' projective112.py 133 67 100 9 134
run projective112-4 120 'PASS_PROJECTIVE_NATIVE 135 272 visits 1 leaves 1' projective112.py 135 5 8 1 5
run projective112-5 120 'PASS_PROJECTIVE_NATIVE 100 202 visits 1 leaves 1' projective112.py 100 1 2 1 4
run projective112-6 120 'PASS_PROJECTIVE_NATIVE 85 172 visits 1 leaves 1' projective112.py 85 3 8 1 9
run projective112-7 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective112.py 82 1 3 1 4
run projective112-8 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective112.py 82 1 4 1 5
run projective112-9 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective112.py 82 1 5 1 4
run projective112-10 120 'PASS_PROJECTIVE_NATIVE 115 232 visits 1 leaves 1' projective112.py 115 3 20 1 3
run projective112-11 120 'PASS_PROJECTIVE_NATIVE 75 152 visits 1 leaves 1' projective112.py 75 1 10 1 4
run projective112-12 120 'PASS_PROJECTIVE_NATIVE 111 224 visits 1 leaves 1' projective112.py 111 3 40 1 3 right
run projective112-13 120 'PASS_PROJECTIVE_NATIVE 88 178 visits 1 leaves 1' projective112.py 88 1 20 3 8 right
run projective112-14 120 'PASS_PROJECTIVE_NATIVE 62 126 visits 1 leaves 1' projective112.py 62 1 32 1 2 right
run projective112-15 120 'PASS_PROJECTIVE_NATIVE 22 46 visits 1 leaves 1' projective112.py 22 1 64 1 3 right
run projective112-16 120 'PASS_PROJECTIVE_NATIVE 21 44 visits 1 leaves 1' projective112.py 21 1 96 1 4 right
run projective112-17 120 'PASS_PROJECTIVE_NATIVE 20 42 visits 1 leaves 1' projective112.py 20 1 128 3 5 right
run projective200-1 120 'PASS_PROJECTIVE_NATIVE 181 364 visits 1 leaves 1' projective200.py 181 37 50 3 74
run projective200-2 120 'PASS_PROJECTIVE_NATIVE 166 334 visits 1 leaves 1' projective200.py 166 71 100 4 71
run projective200-3 120 'PASS_PROJECTIVE_NATIVE 150 302 visits 1 leaves 1' projective200.py 150 67 100 9 134
run projective200-4 120 'PASS_PROJECTIVE_NATIVE 135 272 visits 1 leaves 1' projective200.py 135 5 8 1 5
run projective200-5 120 'PASS_PROJECTIVE_NATIVE 100 202 visits 1 leaves 1' projective200.py 100 1 2 1 4
run projective200-6 120 'PASS_PROJECTIVE_NATIVE 85 172 visits 1 leaves 1' projective200.py 85 3 8 1 9
run projective200-7 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective200.py 82 1 3 1 4
run projective200-8 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective200.py 82 1 4 1 5
run projective200-9 120 'PASS_PROJECTIVE_NATIVE 82 166 visits 1 leaves 1' projective200.py 82 1 5 1 4
run projective200-10 120 'PASS_PROJECTIVE_NATIVE 115 232 visits 1 leaves 1' projective200.py 115 3 20 1 3
run projective200-11 120 'PASS_PROJECTIVE_NATIVE 75 152 visits 1 leaves 1' projective200.py 75 1 10 1 4
run projective200-12 120 'PASS_PROJECTIVE_NATIVE 111 224 visits 1 leaves 1' projective200.py 111 3 40 1 3
run projective200-13 120 'PASS_PROJECTIVE_NATIVE 88 178 visits 1 leaves 1' projective200.py 88 1 20 3 8
run projective200-14 120 'PASS_PROJECTIVE_NATIVE 62 126 visits 1 leaves 1' projective200.py 62 1 32 1 2
run projective200-15 120 'PASS_PROJECTIVE_NATIVE 22 46 visits 1 leaves 1' projective200.py 22 1 64 1 3
run projective200-16 120 'PASS_PROJECTIVE_NATIVE 21 44 visits 1 leaves 1' projective200.py 21 1 96 1 4
printf 'PASS positive linked DN finite certificate sweep\n'
```
