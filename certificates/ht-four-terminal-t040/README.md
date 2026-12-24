# Mixed four-terminal two-root theorem through width ratio 1/25

For the actual finite-part phase function of the mixed four-terminal graph in separated-pin coordinates, every point with **1 < b ≤ 6/5** and **0 < t ≤ 1/25** has exactly two simple positive phase roots. There is no positive-root fold and no zero of the tail coefficient C on that parameter strip. The b=1 and t=0 faces are used only in scaled coefficient enclosures; the statement does not include the physical coincident-pin graph.

The four exact checkers divide the ratio domain into the chart near b=1, with scaled coordinate δ=(b−1)/b ≤ 1/26, and the finite b chart beginning at 26/25. The source checkers certify a negative value at zero and a strictly positive source witness. The endpoint-subtracted density transport bounds use positive Bernstein denominators, exact derivative and edge signs, and dominating opposite signed masses on each side of the possible central positive segment. Together with the strict negative tail, the associated two-turn bound makes two sign crossings exhaustive and simple. Floating values printed after certification are diagnostic only: the decisions use rational arithmetic and integer square-root enclosures.

Replay from this directory with Python 3, SymPy, and NumPy:

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
(
  rc=0
  for f in 01_scaled_source.py 02_scaled_density.py 03_finite_source.py 04_finite_density.py; do
    python3 -u "$f" || { rc=$?; break; }
  done
  echo "chain exit=$rc "
  exit "$rc"
) > replay.log 2>&1
python3 coverage_exact.py replay.log
```

The independent cold run completed all four scripts and found four scaled leaves and 25 finite leaves. Only b in [43/40,27/25] required four adjacent t subslabs. The separate coverage script checks closed rational joins and rejects missing or overlapping interiors.
