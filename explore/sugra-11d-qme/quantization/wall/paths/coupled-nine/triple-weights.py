"""Leading ranks for three quadratics and five ordinary arguments."""

from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).resolve().parent / "five-weights.py"))
eul, mu, target, gen = (M[k] for k in ("eul", "mu", "target", "gen"))
for n in (2, 3, 4):
    C, A = eul(n, 0)
    for w in sorted(A):
        a, b, c, d = [
            sum(
                mu(h, w) * k
                for g, T in C.items()
                if len(g) == n - r
                for h, k in T.items()
            )
            for r in range(4)
        ]
        k = sum(mu(h, w) * v for h, v in A.items())
        print(n, *w, a, b, c, d, k)
print(0)
seen = set()
for n in range(1, 4):
    for h in gen(n, 0)[0]:
        for w in product(*(range(i, j + 1) for i, j in pairwise(h))):
            for i in range(4):
                u = list(w)
                u[i] += 1
                if u == sorted(u):
                    seen.add(tuple(u))
for w in sorted(seen):
    t = [target(j, w, 0, 0) for j in range(1, 4)]
    k = int(w == (0, 0, 0, 1))
    a = []
    for m, f in t:
        k = f - k
        assert k >= 0
        a.extend((m, k))
    print(*w, *a)
