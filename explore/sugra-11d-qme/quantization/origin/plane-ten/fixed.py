"""Polynomial boundary minors in fixed coefficient modules."""

import gc
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
z = run_path(str(here.parent / "plane-nine" / "rational.py"))
x = z["x"]


@cache
def inter(q):
    if q < 5:
        return x["integral"](q)
    assert q == 5
    cols = run_path(str(here / "pbw.py"))["columns"]()
    return {k: {t: list(poly.items()) for t, poly in cols[k].items()} for k in (35, 40)}


class Transfer(z["Transfer"]):
    """Cache repeated initial PBW subwords and alternate the remaining tails."""

    def __init__(self, a, b, c, ordered=False, mix=None):
        super().__init__(a, b, c, False)
        self.ordered = ordered
        self.mix = mix if mix is not None else (((0, 1, 1),) if ordered else ())
        self.go = cache(self.go)

    def act(self, v, j):
        terms = x["Transfer"].act(self, v, j)
        for i, c in enumerate(self.cross):
            for h in range(1, j):
                u = list(v)
                u[i] += h
                terms.append((tuple(u), c, 0))
        if self.ordered:
            for i, t, c in self.mix:
                for h in range(1, j):
                    u = list(v)
                    u[i] += h
                    u[t] += j - h
                    terms.append((tuple(u), c, 0))
            return terms
        out = []
        for w, c, r in terms:
            if len(set(w)) < len(w):
                continue
            sign = (-1) ** sum(i > k for i, k in combinations(w, 2))
            out.append((tuple(sorted(w)), sign * c, sign * r))
        return out

    def go(self, k, v, w):
        if not w:
            return {v: [1]}
        j = w[-1]
        out = {}
        for u, t, r in self.act(v, j):
            t -= r * (k + sum(v))
            if not t and not r:
                continue
            for vv, poly in self.go(k - j, u, w[:-1]).items():
                zz = out.setdefault(vv, [])
                zz.extend([0] * (len(poly) + r - len(zz)))
                for i, h in enumerate(poly):
                    zz[i] += t * h
                if r:
                    for i, h in enumerate(poly):
                        zz[i + 1] += r * h
        return out

    def column(self, q, key):
        k, v = key
        out = {}
        for target, terms in inter(q)[k].items():
            for word, c in terms:
                for u, p in self.go(k, v, word).items():
                    h = out.setdefault((target, u), [])
                    h.extend([0] * (len(p) - len(h)))
                    for i, x in enumerate(p):
                        h[i] += c * x
        for k, p in list(out.items()):
            while p and p[-1] == 0:
                p.pop()
            if not p:
                del out[k]
            else:
                assert len(p) - 1 <= z["remainder"](key) - z["remainder"](k)
        return out


def fixed():
    tests = [
        (4, (1, 1), (2, 2), (), 44, 44, False),
        (3, (1, 1, 1), (2, 2, 2), (), 37, 37, False),
        (2, (1, 1, 1, 1), (2, 2, 2, 2), (), 30, 30, False),
        (1, (1, 1, 1, 1, 1), (2, 2, 2, 2, 2), (), 23, 23, False),
        (3, (1, 1), (3, 3), (), 29, 29, False),
        (2, (1, 1, 1), (3, 3, 3), (), 23, 23, False),
        (1, (1, 1, 1, 1), (3, 3, 3, 3), (), 17, 17, False),
        (3, (-1, 1), (3, 3), (1,), 29, 33, False),
        (2, (-1, 1, 1), (4, 3, 3), (1, 1), 23, 26, False),
        (1, (-1, 1, 1, 1), (5, 3, 3, 3), (1, 1, 1), 17, 19, False),
        (0, (-1, 1, 1, 1, 1), (6, 3, 3, 3, 3), (1, 1, 1, 1), 11, 12, False),
        (2, (1, 1), (4, 4), (), 17, 17, False),
        (1, (1, 1, 1), (4, 4, 4), (), 12, 12, False),
        (2, (-1, 1), (4, 4), (1,), 17, 19, False),
        (1, (-1, 1, 1), (5, 4, 4), (1, 1), 12, 13, False),
        (0, (-1, 1, 1, 1), (6, 4, 4, 4), (1, 1, 1), 7, 7, False),
        (2, (-1, -1), (3, 3), (1,), 17, 19, False),
        (1, (-1, -1, 1), (4, 4, 4), (1, 1), 11, 13, True),
        (0, (-1, -1, 1, 1), (5, 5, 4, 4), (1, 1, 1), 9, 9, True),
        (1, (1, 1), (5, 5), (), 8, 8, False),
        (1, (-1, 1), (2, 5), (1,), 8, 11, False),
        (0, (-1, 1, 1), (3, 5, 5), (1, 1), 4, 6, False),
        (1, (-1, 1), (3, 5), (1,), 8, 10, False),
        (0, (-1, 1, 1), (4, 5, 5), (1, 1), 4, 5, False),
        (1, (-1, 1), (4, 5), (1,), 8, 9, False),
        (0, (-1, 1, 1), (5, 5, 5), (1, 1), 4, 4, False),
        (1, (-1, 1), (5, 5), (1,), 8, 8, False),
        (0, (-1, 1, 1), (6, 5, 5), (1, 1), 4, 4, False),
        (1, (-1, -1), (2, 2), (1,), 9, 10, False),
        (0, (-1, -1, 1), (3, 3, 5), (1, 1), 7, 7, True),
        (1, (-1, -1), (2, 3), (1,), 9, 10, False),
        (0, (-1, -1, 1), (3, 4, 5), (1, 1), 7, 7, True),
        (1, (-1, -1), (2, 4), (1,), 9, 11, False),
        (0, (-1, -1, 1), (3, 5, 5), (1, 1), 7, 7, True),
        (1, (-1, -1), (3, 3), (1,), 9, 9, False),
        (0, (-1, -1, 1), (4, 4, 5), (1, 1), 7, 7, True),
        (1, (-1, -1), (3, 4), (1,), 9, 10, False),
        (0, (-1, -1, 1), (4, 5, 5), (1, 1), 7, 7, True),
        (1, (-1, -1), (4, 4), (1,), 9, 9, False),
        (0, (-1, -1, 1), (5, 5, 5), (1, 1), 7, 7, True),
        (0, (-1, -1, -1), (3, 3, 3), (1, 1), 7, 7, True),
        (0, (-1, -1, -1), (3, 3, 4), (1, 1), 7, 7, True),
        (0, (-1, -1, -1), (3, 4, 4), (1, 1), 7, 7, True),
        (0, (-1, -1, -1), (4, 4, 4), (1, 1), 7, 7, True),
    ]
    print(
        "q A B cross K D0 ordered dimension, outgoing and incoming (rank degree residual)"
    )
    for q, a, b, c, K, start, ordered in tests:
        special = ((0, 1, 1), (0, 2, 1)) if len(a) == 4 and ordered else None
        f = Transfer(a, b, c, ordered, special)
        n = len(f.basis(q, K))
        out = z["analyze"](f, q, K, start) if q else (0, 0, 0)
        inc = z["analyze"](f, q + 1, K, start)
        assert out[0] + inc[0] == n
        print(q, a, b, c, K, start, int(ordered), n, *out, *inc, flush=True)
        del f
        gc.collect()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    fixed()
