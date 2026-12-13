# Completion of the V8_2 two-star list

All eight original V8_2 graphs in the [two-star catalog](scalar.py)
are evaluated. The [signed calculation](../../../../notes/reviews/2026-12-13-double-star.md)
uses 373,563 scalar terms and 13,979,382 terminal terms across
253, 261, 266, 273, 275, 276, 277 and 278. In particular this
completes the catalog on that family. It leaves other topologies
in the historical census. Each row below links the five coefficients
in the [unit frame](../README.md#current-and-orientation-conventions)
and every intermediate digest. The last 14 are Wagner graphs.
Placement $-1$ uses the [termwise partition](partition.md).

| Index | Placement | Scalar terms | Terminal terms | Collected endpoint pairs | Plane rows |
|---|---:|---:|---:|---:|---:|
| [273](273.json) | 1 | 191,809 | 5,295,031 | 1,118,965 | 40,168 |
| [324](324.json) | 0 | 8,278 | 1,733,060 | 374,533 | 38,295 |
| [329](329.json) | −1 | 9,968 | 788,773 | 166,449 | 39,848 |
| [331](331.json) | −1 | 40,948 | 3,253,120 | 691,020 | 34,344 |
| [332](332.json) | −1 | 9,710 | 787,852 | 167,200 | 39,849 |
| [338](338.json) | 0 | 33,318 | 2,498,253 | 544,148 | 35,718 |
| [341](341.json) | −1 | 39,896 | 3,597,613 | 749,273 | 36,757 |
| [342](342.json) | 0 | 11,027 | 608,455 | 125,902 | 33,733 |
| [343](343.json) | 0 | 51,521 | 1,323,430 | 273,991 | 33,933 |
| [351](351.json) | 0 | 61,611 | 838,488 | 248,213 | 37,833 |
| [356](356.json) | 0 | 83,651 | 1,106,398 | 332,854 | 37,446 |
| [358](358.json) | 0 | 25,800 | 328,370 | 57,628 | 30,231 |
| [369](369.json) | −1 | 10,102 | 794,085 | 168,135 | 39,839 |
| [381](381.json) | −1 | 9,978 | 797,131 | 167,683 | 39,829 |
| [387](387.json) | 0 | 61,329 | 582,573 | 171,384 | 38,918 |

For 273 the full replay is in the linked V8_2 check. The [additional
receipt](../../../../notes/reviews/2026-12-13-wagner-more.json) uses
the [same independent real Euler integrations](../../../../notes/reviews/2026-12-13-wagner-eight.md)
on the product and endpoint planes of the 14 Wagner graphs.
Both groups have pairwise distinct absolute values within the group.

Run in this directory. The real Euler calculation checkpoints
each completed graph, and accepts a final `--resume` argument.

~~~sh
set -e
export SV_WMAX=9
python -B scalar.py /tmp/wagner-more 324 329 331 332 338 341 342 343 351 356 358 369 381 387
for i in 324 329 331 332 338 341 342 343 351 356 358 369 381 387
do
  case "$i" in
    324|338|342|343|351|356|358|387) n=0 ;;
    *) n=-1 ;;
  esac
  python -B calculate.py "/tmp/wagner-more/$i.scalar.json" --placement "$n" --cascade --fast | cmp - "$i.json"
done
cd ../../../../notes/reviews
python -B 2026-12-13-wagner-eight.py /tmp/wagner-more --indices 324 329 331 332 338 341 342 343 351 356 358 369 381 387 | cmp - 2026-12-13-wagner-more.json
~~~
