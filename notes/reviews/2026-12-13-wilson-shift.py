"""Independent sign counts and finite joint-shift controls."""

from importlib import import_module

u = import_module("2026-12-13-wilson-pole-jets")
from math import comb
from collections import Counter
from pathlib import Path
import json

jets = u.jets


def counts():
    A = []

    db = json.load(open(jets.HERE / "shift.json"))
    B = {(i, p): kind for i, p, kind, _, _ in db["rows"]}
    for i, g, o in jets.shapes():
        w = jets.Piece(g)
        for pair in jets.pairs(g):
            p = "".join(map(str, pair))
            kind = B[i, p]
            H, F = w.base(pair)
            Y = w.Y.d ** (2 if kind in (1, 2) else 1)
            codes = []
            for a in (0, 1, 2):
                v = 2 - a
                transformed = []
                for x in range(a + 1):
                    for y in range(v + 1):
                        t = sum(
                            f * comb(a - r, x - r) * comb(v - s, y - s)
                            for (d, r, s), f in F.items()
                            if d == a and r <= x and s <= y
                        )
                        if t:
                            transformed.append(t)
                if not transformed:
                    codes.append(("0", "0"))
                    continue

                def code(V):
                    plus = minus = False
                    for t in V:
                        z = t.coeffs()
                        plus = plus or max(z) > 0
                        minus = minus or min(z) < 0
                    return "?" if plus and minus else "+" if plus else "-"

                raw = code(transformed)
                reduced = code([t / Y for t in transformed])
                codes.append((reduced, raw))
            a, b = map("".join, zip(*codes))
            assert a == b
            A.append([i, p, kind, -g.flag, a, b])

    assert [r[:-1] for r in A] == db["rows"]

    def active(row):
        return next((s in "+-" for s in row if s != "0"), False)

    first = [(i, p) for i, p, k, flag, a, b in A if active(a)]
    second = [(i, p) for i, p, k, flag, a, b in A if active(a[::-1])]
    both = [
        (i, p)
        for i, p, k, flag, a, b in A
        if len(set(a) - set("0")) == 1 and "?" not in a
    ]
    assert (len(first), len(second), len(both)) == (45, 45, 19)
    return dict(
        first=first, second=second, strict=both, union=len(set(first) | set(second))
    )


from flint import nmod_mat as N
from math import comb, factorial, prod
from functools import lru_cache


def indices(n, d):
    if not n:
        yield ()
        return
    for x in range(d + 1):
        for rem in indices(n - 1, d - x):
            yield (x,) + rem


def test(m0, m):
    n = len(m)
    degree = prod(m) + m0 * prod(m) // min(m)
    d = degree

    @lru_cache(None)
    def synthetic(k):
        j = [x * r + 1 for x, r in zip(k[1:], m)]
        J = sum(j)
        p = 1 + m0 * k[0]
        return (
            comb(J, p)
            * prod(map(factorial, j))
            * pow(factorial(J + n - 1), -1, prime)
            % prime
        )

    prime = 1000000007
    I = list(indices(n + 1, d))
    for r in range(d, d + 8):
        R = list(indices(n + 1, r))
        t = N(
            [[synthetic(tuple(a + b for a, b in zip(i, j))) for i in I] for j in R],
            prime,
        )
        k = t.rank()
        if k == len(I) - 1:
            return [m0, m, d, r, len(I), len(R), k]
    raise ValueError(m0, m, k, len(I))


if __name__ == "__main__":
    tests = [
        test(2, [1, 1, 1]),
        test(2, [1, 1, 1, 1]),
        test(1, [2, 1, 1]),
        test(1, [2, 1, 1, 1]),
    ]
    print(json.dumps(dict(tests=tests, **counts()), separators=(",", ":")))
