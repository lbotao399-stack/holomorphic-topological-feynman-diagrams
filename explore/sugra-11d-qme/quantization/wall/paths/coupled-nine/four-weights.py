"""Euler and branching ranks of the fourfold active-row test."""

from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).with_name("five-weights.py")))
eul, mu, target, gen = (M[k] for k in ("eul", "mu", "target", "gen"))


def pure(n):
    C, A = eul(n, 5 if n == 5 else 0)
    for w in sorted(A):
        a, b, c, d, e = [
            sum(
                mu(h, w) * k
                for g, M in C.items()
                if len(g) == n - r
                for h, k in M.items()
            )
            for r in range(5)
        ]
        k = sum(mu(h, w) * max(v, 0) for h, v in A.items())
        yield w, (a, b, c, d, e, k)


def report():
    for n in (2, 3, 4, 5):
        for w, d in pure(n):
            print(n, *w, *d)
    print(0)
    seen = set()
    for n in range(1, 5):
        for h in gen(n, 0)[0]:
            for w in product(*(range(i, j + 1) for i, j in pairwise(h))):
                for i in range(4):
                    u = list(w)
                    u[i] += 1
                    if u == sorted(u):
                        seen.add(tuple(u))
    for w in sorted(seen):
        t = [target(j, w, 0, 0) for j in range(1, 5)]
        k = 0
        a = []
        for j, (m, f) in enumerate(t, 1):
            k = f - k
            if w[0] <= -2:
                assert k >= 0
            a.extend((m, k))
        if w[0] <= -2 and t[-1][0]:
            print(*w, *a)


if __name__ == "__main__":
    report()
