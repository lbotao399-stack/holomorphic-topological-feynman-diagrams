# Real Euler checks on eight Wagner evaluations

For the [termwise calculation](../../explore/circuit-general/bulk3-angular/wagner/partition.md)
the [replay](2026-12-13-wagner-eight.py) gives this
[receipt](2026-12-13-wagner-eight.json). The [original-label tests](2026-12-13-wagner-bare.md)
use 6,800 fibre determinants in total in addition to the two density
points per index. They compare the original currents to the full
signed scalar table after reversing both stars.

The 42,919 original scalar terms reduce to 2,190,935 terminal terms.
Check each terminal cut and reconstruct the products and endpoints.
Use the [126-pivot calibration](2026-12-13-wagner-cascade.md) on
the two planes separately, retaining the two-point contribution
until the last sum. These tests share the terminal stream and
endpoint plane with the production calculation. They use real Euler
equations in place of the final boundary integration. All coefficients
agree. Enclosing the three zeta values by their alternating-series
transforms gives a gap between any two absolute values greater than
$$
  261901168333280711733541123641899939223411 / 2^{180}.
$$
The smallest gap is between 371 and 328.

## Pair and anchor choices

The [independent reconstruction](2026-12-13-wagner-eight-shapes.py)
and [shape receipt](2026-12-13-wagner-eight-shapes.json) first check
all eleven-edge entries of the two-star catalog. Suppress the marked
paths and replace both indicated trivalent stars by triangles, merging
equal edges. On each of these 39 reduced graphs the complement on
the six remaining vertices consists of two disjoint paths of length
two. Each path supplies a middle vertex for the spectator and a
linked pair at its ends. The opposite path supplies the anchors.
There are eight such entries from V8_2 and 31 from V8_4.

For the eight integrations in this review, assign each finite
edge of scalar exponent $\alpha_e$ the power $8-\alpha_e$,
then join each finite vertex to infinity with power sixteen minus
the sum at that vertex. The independent seven-vertex test checks
all incident sums, 901,299 pair bounds and 1,502,165 triple bounds.
The least pair margin is one. The least triple margin is two on
328 and 371 and one elsewhere. Reading the pair, spectator and
anchor powers from this single completed graph reproduces each
initial signed term, including the integer factorial product.
The check also verifies every scalar, terminal, product, endpoint
and combined plane digest and re-adds the three final contributions.

For the four indices allowing the chart to vary, the minimum sum
of the two candidate charges at infinity is three. The allocation
counts below include boundary terms. Forced choices count those
whose opposite chart has negative total charge on the linked pair.

| Index | First chart | Second chart | Forced first | Forced second |
|---|---:|---:|---:|---:|
| 327 | 4,823 | 4,830 | 476 | 108 |
| 328 | 1,771 | 1,152 | 56 | 56 |
| 371 | 1,723 | 1,189 | 56 | 56 |
| 382 | 4,830 | 4,763 | 468 | 108 |

## Replay

Run from the project root. Each graph uses its own scratch files.
The last command accepts `--resume` to reuse completed individual
checks. Omit the option for a fresh review.

~~~sh
(
  set -e
  cd explore/circuit-general/bulk3-angular/wagner
  export SV_WMAX=9
  python -B scalar.py /tmp/eight 321 325 326 327 328 339 371 382
  for i in 321 325 326 339 327 328 371 382
  do
    case "$i" in
      321|325|326|339) n=0 ;;
      *) n=-1 ;;
    esac
    python -B calculate.py "/tmp/eight/$i.scalar.json" --placement "$n" --cascade --fast | cmp - "$i.json"
  done
)
SV_WMAX=9 python -B notes/reviews/2026-12-13-wagner-eight-shapes.py /tmp/eight | cmp - notes/reviews/2026-12-13-wagner-eight-shapes.json
SV_WMAX=9 python -B notes/reviews/2026-12-13-wagner-eight.py /tmp/eight | cmp - notes/reviews/2026-12-13-wagner-eight.json
~~~
