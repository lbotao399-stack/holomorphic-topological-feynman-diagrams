"""Convert the required highest channels to coordinate tests on quadratic fields."""

import os
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from flint import nmod_mat

from active import K, pairrecords
from algebra import P, channels, data, indices, reduceq
from coproduct import targets7


def beta(w):
    return tuple(5 - x for x in w[::-1])


def prepare(n, source, target):
    for v in (*source, *target):
        assert all(x < y for x, y in zip(beta(v), (15, 15, 7, 7, 3)))
    mu = 0
    with open(f"o{n}", "w") as f:
        for b in target:
            items = []
            for a in source:
                cc = channels(a).get(b, [])
                if not cc:
                    continue
                C = [z for s, z in cc]
                k = len(C)
                selection = sorted(set.union(*(set(z) for z in C)))
                for piv in combinations(selection, k):
                    A = nmod_mat([[z.get(i, 0) for z in C] for i in piv], P)
                    if A.rank() == k:
                        break
                B = A.inv()
                raw = defaultdict(dict)
                for i in indices:
                    for j, l in combinations_with_replacement(indices, 2):
                        q = i, j, l
                        v = Counter(dict(reduceq(*q)))
                        for r in range(k):
                            t = sum(v[m] * int(B[r, s]) for s, m in enumerate(piv)) % P
                            if t:
                                raw[r][(4 - i, 4 - j, 4 - l)] = t
                for r in range(k):
                    items.append(
                        (
                            *beta(a),
                            r,
                            len(raw[r]),
                            *(u for key, t in raw[r].items() for u in (*key, t)),
                        )
                    )
            print(*beta(b), len(items), file=f)
            for rec in items:
                print(*rec, file=f)
            mu += len(items)
    print(n, len(source), len(target), mu)


_, forms, _ = data()
A = {}
for h in range(3, 8):
    A[h] = sorted(set(K(h)) & set(forms))
    with open(f"t{h}", "w") as f:
        for w in A[h]:
            print(*beta(w), forms[w], file=f)
    if h == 3:
        Path("o3").touch()
    else:
        prepare(h, A[h - 1], A[h])
F = pairrecords()
sources = sorted(targets7())
B = sorted({w for v in sources for w in channels(v) if w in F})
C = sorted({w for w in channels((4, 2, 1, 1, 0)) if w in F})
Path("upper").mkdir(exist_ok=True)
os.chdir("upper")
for h, S in [(76, [(5, 1, 1, 1, -2)]), (77, sources), (78, B), (79, C)]:
    with open(f"t{h}", "w") as f:
        for w in S:
            print(*beta(w), F[w], file=f)
    print(h, len(S), sum(F[w] for w in S))
Path("o76").touch()
prepare(77, [(5, 1, 1, 1, -2)], sources)
prepare(78, sources, B)
prepare(79, [(4, 2, 1, 1, 0)], C)
