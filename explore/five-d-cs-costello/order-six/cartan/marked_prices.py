"""Exact simultaneous envelopes of the integrated marked rank polynomial."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
from pathlib import Path
import argparse
import json

here = Path(__file__).resolve().parent


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def corners(rows):
    assert sorted(
        tuple(z) for z, l, u in rows if z.count(0) == 2 and z.count(1) == 1
    ) == [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
    out = set()
    for a, b, c in combinations(rows, 3):
        i, j, k = cross(b[0], c[0]), cross(c[0], a[0]), cross(a[0], b[0])
        d = dot(a[0], i)
        if d == 0:
            continue
        for x, y, z in product(set(a[1:]), set(b[1:]), set(c[1:])):
            num = tuple(
                (x * r + y * s + z * t) * (1 if d > 0 else -1)
                for r, s, t in zip(i, j, k)
            )
            den = abs(d)
            if all(l * den <= dot(q, num) <= u * den for q, l, u in rows):
                g = gcd(*num, den)
                out.add((tuple(t // g for t in num), den // g))
    assert out
    return sorted(out)


def load(cores):
    tabs = {}
    for stem, groups in [
        ("rank_prices", [1]),
        ("triangle_prices", [3]),
        ("primal_prices", [0, 2]),
    ]:
        if not any(k in groups for k in cores):
            continue
        rec = json.loads((here / (stem + ".json")).read_text())
        assert rec["denominator"] == 14370048000 * 2**112
        probes = rec["directions"]
        files = rec["streams"]
        if groups == [1]:
            files = {"11": dict(stream=files[0])}
        for d, row in files.items():
            g = groups[0] if len(groups) == 1 else int(d[0])
            if g not in cores:
                continue
            name = d if ":" in d else f"{g}:{d}"
            bounds = [
                (q, l - w, u - v)
                for q, (l, v, u, w) in zip(probes, row["stream"]["prices"], strict=True)
            ]
            if g in (0, 2):
                bounds.append(([0, 0, 1], 0, 0))
            tabs[name] = corners(bounds)
    expected = {0: (0, 6, 8), 1: (11,), 2: (0, 2), 3: (0, 2, 3, 4, 9)}
    assert set(tabs) == {f"{g}:{d}" for g in cores for d in expected[g]}
    return tabs


def enclose(tabs, z):
    result = [F(), F()]
    for corners in tabs.values():
        a = [F(dot(z, x), d) for x, d in corners]
        result[0] += min(a)
        result[1] += max(a)
    return [v * 10**12 / (14370048000 * 2**112) for v in result]


def clip(pair):
    x, y = pair
    return [x.numerator // x.denominator, -(-y.numerator // y.denominator)]


def envelope(tabs):
    entries = {"corners": {s: len(v) for s, v in tabs.items()}}

    def p(s):
        return enclose(tabs, [1, s, s * s])

    def h(s):
        return enclose(tabs, [0, 1, 2 * s])

    entries["powers"] = [clip(f) for f in [p(0), h(0), enclose(tabs, [0, 0, 1])]]
    if entries["powers"][2][1] < 0:
        t = 1
        while max(p(t)[1], h(t)[1]) >= 0:
            t *= 2
        k = 0
        while t - k > 1:
            j = (t + k) // 2
            if max(p(j)[1], h(j)[1]) < 0:
                t = j
            else:
                k = j
        k, t = 100 * k, 100 * t
        while t - k > 1:
            j = (k + t) // 2
            s = F(j, 100)
            if max(p(s)[1], h(s)[1]) < 0:
                t = j
            else:
                k = j
        s = F(t, 100)
        entries.update(start=str(s), value=clip(p(s)), slope=clip(h(s)))
        assert max(entries["value"][1], entries["slope"][1]) < 0

    entries["ranks"] = {str(n): clip(p(n * n)) for n in range(1, 12)}
    return entries


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--planar", action="store_true")
    planar = p.parse_args().planar
    groups = ["3", "13"] if planar else ["3", "13", "0", "2", "02", "0123"]
    tabs = load([1, 3] if planar else [0, 1, 2, 3])
    print(
        json.dumps(
            {g: envelope({k: v for k, v in tabs.items() if k[0] in g}) for g in groups},
            indent=2,
        )
    )
