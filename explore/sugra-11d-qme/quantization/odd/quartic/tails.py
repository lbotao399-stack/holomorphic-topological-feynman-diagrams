"""Pieri bounds on the tails of the three marked rows at degree five."""

from active import K, pairrecords, productL
from algebra import passive

F = pairrecords()
H = passive("fifth.log")
for s in (5, 6, 7):
    weights = K(5) if s == 5 else H
    for e in range(8, 18):
        if s == 5 and e < 15 or s == 6 and e < 14 or s == 7 and 8 < e < 14:
            continue
        n = sum(
            mult * count * F.get(w, 0)
            for v, mult in weights.items()
            if sum(v) == s and v[0] <= 6
            for w, count in productL(v, e - s + 1).items()
        )
        assert n == (3 if (s, e) == (7, 8) else 0)
        print(s, e, n)
