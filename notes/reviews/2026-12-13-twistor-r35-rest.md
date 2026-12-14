# Remaining 57 level-three five-spoke wheel tensors

The [dual integration](2026-12-13-twistor-wheels.md) independently
reproduces all 57 bare responses and 2,736 first readings in the
[last array](../../explore/circuit-general/twistor-completion/first/wheel_r35.json).
The earlier checks cover [435](2026-12-13-twistor-wheels.md) and
[442, 454 and 484](2026-12-13-twistor-r35.md), giving 61 nonzero R3
graphs in total.

| Production nodes | Graphs |
|---:|---:|
| 441 | 4 |
| 471 | 37 |
| 489 | 16 |

At fresh resistance points the independent classical product rules
used 136,602 grounded solves in 172 graph and prime pairs. Graph
443 used four primes and the other 56 graphs used three each.
The exact dual contraction took 3,500,803 nonzero prefix terms
against 121 spanning trees each, giving 423,597,163 products.
The dual tables contained 344,367 histograms. Every coefficient
agrees with the signed first tensors, including the full original
edge order.

The [receipt](2026-12-13-twistor-r35-rest.jsonl) gives each graph's
checks and current digest. Set the archive to the root of the
numbered directories and run from here.

~~~sh
rows=../../explore/circuit-general/twistor-completion/first/wheel_r35.json
indices=$(python3 -c 'import json,sys
print(*(r["index"] for r in json.load(open(sys.argv[1]))))' "$rows")
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-twistor-wheels.py \
  "$archive" $indices | cmp - 2026-12-13-twistor-r35-rest.jsonl
~~~
