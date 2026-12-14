"""Odd-dimensional mixed cycles. Doubled rim powers and doubled log-radius tilts."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from random import Random
import json
from signed_spoke import outer_signed
from one import add, beta, poles, shuffle, tidy


@cache
def product(d, h, r, i, u, j):
    v = Counter()
    for (a, b, w), A in beta(h, r, i):
        for (c, e, z), B in beta(h, u, j):
            k = d - 1 - h - r - u + b + e
            for w2, m in shuffle(w, z):
                for power in (k, k + 2):
                    add(v, outer_signed(3 - 2 * d + a + c, power, w2), 2 * m * A * B)
    return tidy(v)


def data(d, b, c):
    assert d % 2 and d >= 3 and len(b) == len(c) >= 3 and c[-1] == 0
    f = b[-1]
    assert 0 < f < d and not f % 2 and all(z % 2 and z < d for z in b[:-1])
    assert all(abs(c[i] - c[j]) < b[i] + b[j] for i in range(len(b)) for j in range(i))
    h = d - f
    pp = []
    for sign in (1, -1):
        v = []
        for z, a in zip(b[:-1], c[:-1]):
            assert (f - z + sign * a) % 2 == 0
            v.extend((f - z + sign * a) // 2 - 2 * i for i in range((d - z) // 2))
        assert 2 * len(v) > f and max(Counter(v).values()) <= 2
        assert len({r % 2 for r, k in Counter(v).items() if k == 2}) <= 1
        pp.append(tuple(sorted(v)))
    A, B = pp
    assert B == tuple(2 - h - r for r in A[::-1])
    return h, A, B


def value(d, b, c):
    h, A, B = data(d, b, c)
    v = Counter()
    for r, i, x in poles(A):
        for u, j, y in poles(B):
            add(v, product(d, h, r, i, u, j), x * y)
    v = Counter(dict(tidy(v)))
    assert not set(v) - {
        "",
        "xx",
        "tc",
        "cc",
        "lcc",
        "lxx",
        "xtx",
        "sxtc",
        "sctx",
        "stcx",
        "stxc",
    }, v
    assert v["tc"] == -v["cc"]
    assert v["lcc"] == -v["lxx"] == 2 * v["xtx"]
    assert v["sxtc"] == v["sctx"] and 2 * v["sxtc"] == v["stcx"] == v["stxc"]
    return v[""], v["xx"] * F(1, 8) - v["tc"] * F(1, 24), v["lcc"] * F(21, 16), v["sxtc"]


def test():
    rand = Random(9277)
    dig = sha256()
    total = Counter()
    examples = []
    for d in range(3, 22, 2):
        sec = Counter()
        for m in (2, 3, 4):
            seen = set()
            for k in range(10000):
                f = rand.randrange(2, d, 2)
                b = tuple(rand.randrange(-3 if k % 3 == 0 else 1, d, 2) for _ in range(m)) + (
                    f,
                )
                c = tuple(
                    rand.choice(range(-a - f + 2, a + f, 2)) if a + f > 1 else 1 for a in b[:-1]
                ) + (0,)
                try:
                    h, A, B = data(d, b, c)
                except AssertionError:
                    continue
                if (h, *sorted((A, B))) in seen:
                    continue
                seen.add((h, *sorted((A, B))))
                vals = value(d, b, c)
                assert vals == value(d, b, tuple(-x for x in c))
                row = (d, b, c, list(map(str, vals)))
                dig.update((str(row) + "\n").encode())
                sec[m + 1] += 1
                total["signed"] += int(min(b) < 0)
                total["upper_subtractions"] += int(max(A) + max(B) >= f)
                total["double"] += int(len(set(A)) != len(A))
                total["weight_four"] += bool(vals[-1])
                if len(examples) < (d - 1) // 2 and vals[-1]:
                    examples.append(row)
                if len(seen) >= 25:
                    break
        product.cache_clear()
        outer_signed.cache_clear()
        total["cases"] += sum(sec.values())
        total[str(d)] = dict(sec)
    return dict(counts=total, examples=examples, sha256=dig.hexdigest())


if __name__ == "__main__":
    print(json.dumps(test(), indent=2))
