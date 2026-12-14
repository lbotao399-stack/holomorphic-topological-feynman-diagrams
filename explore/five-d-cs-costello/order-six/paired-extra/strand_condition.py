"""Exact shifts of the two mass moments on surviving bypass events."""

from functools import lru_cache
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
from pathlib import Path
from itertools import combinations_with_replacement
import json, sys
import strand_bypass as bypass

here = Path(__file__).resolve().parent


def shifts(index):
    q = tuple((index >> (3 * i)) & 7 for i in range(7))
    ids = [i for i, t in enumerate(q) if t] + [7]
    return [
        (i + 8 * j, tuple(t + (k == i) + (k == j) for k, t in enumerate(q)))
        for i, j in combinations_with_replacement(ids, 2)
    ]


@lru_cache(None)
def value(x, y):
    return 10**6 - bypass.probability(x, y)


def tables():
    keys = [
        tuple(map(int, line.split()))
        for line in (here / "strand_bypass.pairs").read_text().splitlines()
    ]
    raw = bypass.table().splitlines(True)
    base = "".join(raw[: 1 + len(keys)])
    tail = "".join(raw[1 + len(keys) :])
    lines = [str(len(keys)) + "\n"]
    for x, y in keys:
        a, b = shifts(x), shifts(y)
        lines.append(f"{x} {y} {len(a)*len(b)}\n")
        for i, u in a:
            for j, v in b:
                p = value(u, v)
                lines.append(f"{i} {j} {p}\n")
    value.cache_clear()
    return base + "".join(lines) + tail


def receipt(data, p, F, tab):
    old = "".join(row.split(" ", 2)[2] + "\n" for row in data.splitlines())
    base = bypass.receipt(old, p, F, bypass.table())
    assert base == json.loads((here / "strand_bypass.json").read_text())
    rows = [list(map(int, x.split())) for x in data.splitlines()]
    widths = Counter()
    for idx, (
        (
            extra,
            changed,
            gain,
            packed,
            active,
            prior,
            _,
            _,
            j,
            lo,
            full,
            part,
            rej,
            rec,
        ),
        (_, _, w),
    ) in enumerate(zip(rows, p, strict=True)):
        assert j == idx and 0 <= changed <= part and 0 <= extra <= changed * 10**6
        r = (lo + part) * 10**6 - rej - prior - gain - packed - extra
        assert r >= 0
        v, m = bypass.path.sweep.b.prim(w)
        widths[v] += m * Q(r, 10**6 * 720**2)
    limits = {}
    top = json.loads((here.parent / "cartan" / "mesh_bounds.json").read_text())[
        "sixth20"
    ]
    roots = json.loads((here / "strand_four.json").read_text())
    for h in (4, 5):
        d = str(2 * h - 6)
        s = list(map(Q, roots["answers"][d]["shift"]))

        def adjust(row):
            return row[h] + sum(q * r for q, r in zip(s, row))

        radius = sum(abs(adjust(v)) * m for v, m in widths.items())
        assert radius < Q(base["limits"][d]["radius"])
        low, high = bypass.path.sweep.b.bound(
            [adjust(row) for row in zip(*F)], bypass.path.sweep.b.enclosure()
        )
        corr = [t * s[-1] / 10**20 for t in top]
        low -= radius + max(corr)
        high += radius - min(corr)
        limits[d] = dict(
            radius=str(radius), limits_milli=[low * 1000 // 1, -((-high * 1000) // 1)]
        )

    def cost(n):
        return (
            limits["2"]["limits_milli"][1] + n * n * limits["4"]["limits_milli"][1]
        ) * 10**17 + top[1] * n**4

    rank = next(k for k in range(1, base["threshold"]) if cost(k) < 0)
    return dict(
        table_digest=sha256(tab.encode()).hexdigest(),
        digest=sha256(data.encode()).hexdigest(),
        active=sum(x[1] for x in rows),
        extra_millionths=sum(x[0] for x in rows),
        limits=limits,
        threshold=rank,
        scaled_upper=cost(rank),
    )


if __name__ == "__main__":
    p, F = bypass.path.sweep.b.terms()
    tab = tables()
    print(
        json.dumps(receipt(bypass.generate(sys.argv[1], p, tab), p, F, tab), indent=2)
    )
