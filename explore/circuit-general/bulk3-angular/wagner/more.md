# Completion of the V8_2 two-star list

All eight original V8_2 graphs in the [two-star catalog](scalar.py)
are evaluated. The [signed calculation](../../../../notes/reviews/2026-12-13-double-star.md)
uses 373,563 scalar terms and 13,979,382 terminal terms across
253, 261, 266, 273, 275, 276, 277 and 278. In particular this
completes the catalog on that family. It leaves other topologies
in the historical census. Each row below links the five coefficients
in the [unit frame](../README.md#current-and-orientation-conventions)
and every intermediate digest. The last 20 are Wagner graphs.
Placement $-1$ uses the [termwise partition](partition.md).

| Index | Placement | Scalar terms | Terminal terms | Collected endpoint pairs | Plane rows |
|---|---:|---:|---:|---:|---:|
| [273](273.json) | 1 | 191,809 | 5,295,031 | 1,118,965 | 40,168 |
| [323](323.json) | −1 | 48,093 | 2,804,876 | 612,800 | 37,841 |
| [324](324.json) | 0 | 8,278 | 1,733,060 | 374,533 | 38,295 |
| [329](329.json) | −1 | 9,968 | 788,773 | 166,449 | 39,848 |
| [331](331.json) | −1 | 40,948 | 3,253,120 | 691,020 | 34,344 |
| [332](332.json) | −1 | 9,710 | 787,852 | 167,200 | 39,849 |
| [333](333.json) | −1 | 48,626 | 4,903,382 | 1,044,233 | 35,482 |
| [338](338.json) | 0 | 33,318 | 2,498,253 | 544,148 | 35,718 |
| [340](340.json) | −1 | 41,814 | 2,089,723 | 437,363 | 38,815 |
| [341](341.json) | −1 | 39,896 | 3,597,613 | 749,273 | 36,757 |
| [342](342.json) | 0 | 11,027 | 608,455 | 125,902 | 33,733 |
| [343](343.json) | 0 | 51,521 | 1,323,430 | 273,991 | 33,933 |
| [351](351.json) | 0 | 61,611 | 838,488 | 248,213 | 37,833 |
| [356](356.json) | 0 | 83,651 | 1,106,398 | 332,854 | 37,446 |
| [358](358.json) | 0 | 25,800 | 328,370 | 57,628 | 30,231 |
| [359](359.json) | 0 | 140,877 | 2,503,949 | 470,924 | 34,929 |
| [369](369.json) | −1 | 10,102 | 794,085 | 168,135 | 39,839 |
| [381](381.json) | −1 | 9,978 | 797,131 | 167,683 | 39,829 |
| [384](384.json) | −1 | 41,560 | 2,107,724 | 445,494 | 38,024 |
| [387](387.json) | 0 | 61,329 | 582,573 | 171,384 | 38,918 |
| [402](402.json) | 0 | 6,483 | 1,478,454 | 363,967 | 39,765 |

For 273 the full replay is in the linked V8_2 check. The [additional
receipt](../../../../notes/reviews/2026-12-13-wagner-more.json) uses
the [same independent real Euler integrations](../../../../notes/reviews/2026-12-13-wagner-eight.md)
on the product and endpoint planes of the 20 Wagner graphs.
Both groups have pairwise distinct absolute values within the group.

Run in this directory. The real Euler calculation checkpoints
each completed graph, and accepts a final `--resume` argument.

~~~sh
set -e
export SV_WMAX=9
python -B scalar.py /tmp/wagner-more 323 324 329 331 332 333 338 340 341 342 343 351 356 358 359 369 381 384 387 402
for i in 323 324 329 331 332 333 338 340 341 342 343 351 356 358 359 369 381 384 387 402
do
  case "$i" in
    324|338|342|343|351|356|358|359|387|402) n=0 ;;
    *) n=-1 ;;
  esac
  python -B calculate.py "/tmp/wagner-more/$i.scalar.json" --placement "$n" --cascade --fast | cmp - "$i.json"
done
cd ../../../../notes/reviews
python -B 2026-12-13-wagner-eight.py /tmp/wagner-more --indices 323 324 329 331 332 333 338 340 341 342 343 351 356 358 359 369 381 384 387 402 | cmp - 2026-12-13-wagner-more.json
~~~

## A separate positive value at 366

Use the [signed reduction](signed.md) with placement zero. Graph
[366](366.json) has minimum paired power zero and strict triple
margin one. The spectator may be separated into charge classes.
Each class exits to the same convergent terminal sectors as in the
signed calculation, here without the extra moment. The 103,169
input terms yield $6{,}414+2{,}423{,}605+4{,}295{,}271=6{,}725{,}290$
terminal terms. In the same unit frame the integral is
$$
-\frac{3303910684663541}{234657135820800000}
+\frac{97857082981351}{814781721600000}\zeta(3)
+\frac{22433}{838252800}\zeta(3)^2
+\frac{197094421319}{1810626048000}\zeta(5)
-\frac{69317923}{287400960}\zeta(7).
$$
The [independent integration](../../../../notes/reviews/2026-12-13-wagner-366.json)
gives a positive lower bound using the same Euler series enclosure.
For reproduction use the three stages in [the driver instructions](signed.md)
with 366 in place of 401, followed in the review directory by

~~~sh
python3 -B 2026-12-13-wagner-signed.py "$archive" --index 366 | cmp - 2026-12-13-wagner-366.json
~~~

## Graph 361

The [second signed calculation](361.json) uses placement zero.
The 116,279 scalar terms give $4{,}347{,}122$ path terms,
$8{,}691{,}188$ products and $3{,}495$ two-point terms. With zero
minimum pair power and a unit triple margin, each terminal
integrates separately. After collection there are 3,010,221 endpoint
pairs and 170 canonical two-point integrals. Their sum with the
products in the same normalization is
$$
-\frac{5370515483363531}{78219045273600000}
+\frac{1950399997225957}{3259126886400000}\zeta(3)
-\frac{558947}{4191264000}\zeta(3)^2
+\frac{386021741873}{724250419200}\zeta(5)
-\frac{244952633}{205286400}\zeta(7).
$$
The [Euler replay](../../../../notes/reviews/2026-12-13-wagner-361.json)
has a strictly positive lower endpoint. Run the signed commands for
366 above with 361 throughout. The 333 calculation uses the ordinary
partitioned driver in the table, including the independent check.

## Graph 362

At placement zero, all 129,233 scalar terms of [362](362.json)
reduce to paths and products. The paired power and the triple
margin are both at least one. Of the 6,974,193 terminal terms,
1,974,393 are paths, leaving 1,264,444 collected endpoint pairs,
and 4,999,800 are products. There is no two-point remainder.
The 35,985 plane rows integrate to
$$
 \frac{3919673672037569}{21332466892800000}
 -\frac{866653970539871}{543187814400000}\zeta(3)
 -\frac{1673797}{25147584000}\zeta(3)^2
 -\frac{5169955993451}{3621252096000}\zeta(5)
 +\frac{290868469}{91238400}\zeta(7).
$$
The [independent Euler integration](../../../../notes/reviews/2026-12-13-wagner-362.json)
confirms all five coefficients and gives a strictly positive lower
endpoint. Substitute 362 for 366 throughout the signed commands above.
