"""Assemble the 200 marked four-loop slots and solve the two scalar equations."""

import json
import sys
from collections import Counter
from itertools import chain, combinations, pairwise, permutations
from math import factorial, prod
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import real_channels as rc
import reduced as theta

F = sp.Rational
t = rc.pi2


def read(file):
    lines = (HERE / (file + ".log")).read_text().splitlines()
    return [s.split() for s in lines if s.strip()]


def get(file, prefix):
    (row,) = [s for s in read(file) if " ".join(s).startswith(prefix)]
    return row


def pair(row, at=-2):
    return F(row[at]) + F(row[at + 1]) * t


def report(label, x, scale=10**20):
    a, b = sorted(x.subs(t, v) * scale for v in (rc.low, rc.high))
    lo = sp.floor(a)
    assert lo < a <= b < lo + 1
    print(label, x.subs(t, 0), x.diff(t), "times", scale, "between", lo, lo + 1)


def canonical(chains):
    # Keep parallel paths distinct. A reversal also reverses all marks.
    edges = Counter((min(c[0], c[-1]), max(c[0], c[-1]), len(c)) for c in chains)
    assert all(a < b for a, b, _ in edges)
    reps = Counter(
        tuple(
            sorted(
                (min(s[i], s[j]), max(s[i], s[j]), length, n)
                for (i, j, length), n in edges.items()
            )
        )
        for s in permutations(range(6))
    )
    key = min(reps)
    return key, reps[key] * prod(factorial(n) for n in edges.values())


def census(check):
    """Independent six-vertex census, including the order of the flags."""
    graphs = json.loads(
        (HERE.parents[4] / "deepen/o3/higher_orders/four-loop-graphs.json").read_text()
    )
    originals = {}
    old = {}
    for i, g in enumerate(graphs):
        key, aut = canonical(g["chains"])
        assert aut == g["aut"] and key not in originals
        originals[key] = i
        for j in range(6, 10):
            simple = [[v for v in c if v != j] for c in g["chains"]]
            old.setdefault(canonical(simple)[0], []).append((i, j))
    assert len(graphs) == 50 and len(old) == 34
    slots = list(old.values())
    groups = [
        [(i, j) for i in r for j in range(6, 10)] for r in (range(3), range(3, 11))
    ]
    assert set(groups[0] + groups[1]) == set(chain.from_iterable(slots[:10]))
    marks = {
        10: (0, 1, 3),
        12: (0, 1, 4),
        13: (0, 1, 8),
        15: (0, 5, 8),
        19: (1, 2, 3),
        21: (1, 2, 8),
        28: (0, 1, 3),
        31: (0, 1, 6),
        32: (0, 5, 8),
        33: (0, 1, 2),
    }
    for classes in ([11, 14, 17, 20, 22, 23, 24, 25, 26, 27], [16, 18, 29, 30], marks):
        groups.append([v for i in classes for v in slots[i]])
    assert sorted(chain.from_iterable(groups)) == [
        (i, j) for i in range(50) for j in range(6, 10)
    ]
    counts = list(map(len, groups))
    assert counts == [12, 32, 30, 34, 92] and slots[33] == [(45, 9)]
    print("200 slots, 34 classes", *counts)
    assert set(check) == set(marks)
    for i, m in marks.items():
        chains = [
            [p[0]] + ([6 + m.index(j)] if j in m else []) + [p[-1]]
            for j, p in enumerate(graphs[32 if i < 28 else 42]["chains"])
        ]
        key, aut = canonical(chains)
        assert list(old).index(key) == i
        flags = [[] for _ in range(9)]
        n = 0
        for path in chains:
            for v, w in pairwise(path):
                flags[v].append(n)
                flags[w].append(n + 1)
                n += 2
        for j in range(3):
            flags[6 + j].append(n + j)
        flag = (-1) ** sum(
            a > b for a, b in combinations(chain.from_iterable(flags), 2)
        )
        visits = Counter()
        for j, c in enumerate(chains):
            for h in range(1, len(c)):
                extra = chains.copy()
                extra[j] = c[:h] + [9] + c[h:]
                new = canonical(extra)[0]
                if new in originals:
                    visits[originals[new]] += 1
        assert set(visits) == {g for g, _ in slots[i]}
        for g in visits:
            assert visits[g] * graphs[g]["aut"] == aut * sum(
                w == g for w, _ in slots[i]
            )
        assert check[i] == (len(slots[i]), aut, flag)


def aggregate():
    sp0 = {int(s[1]): F(s[2]) for s in read("marked_sp") if s[0] == "graph"}
    assert sorted(sp0) == [0, 1, 2] and sum(sp0.values()) == F(
        get("marked_sp", "sum ")[-1]
    )
    k4 = {
        int(s[1]): F(s[3]) + t * F(s[5])
        for s in read("marked_k4")
        if s[0] == "graph" and s[2] == "pi2"
    }
    assert sorted(k4) == list(range(3, 11))
    first = sum(sp0.values()) + sum(k4.values())
    assert first == pair(get("marked_k4", "cum ")[2::2])
    prism = {int(s[0]): pair(s) for s in read("marked_prism") if s[0].isdigit()}
    assert sorted(prism) == [11, 14, 17, 20, 22, 23, 24, 25, 26, 27]
    assert sum(prism.values()) == pair(get("marked_prism", "marked prism subtotal"))
    paired = {int(s[1]): pair(s, -4) for s in read("marked_pairs") if s[0] == "row"}
    off = {int(s[1]): pair(s, -4) for s in read("marked_double") if s[0] == "row"}
    together = {
        int(s[1]): pair(s, -4)
        for s in read("marked_double")
        if s[0] == "class" and s[2] != "slots"
    }
    assert sorted(paired) == [32, 35, 42] and sorted(together) == sorted(off) == [
        16,
        18,
        29,
        30,
    ]
    for i, tag in ((16, 32), (18, 35), (29, None), (30, 42)):
        assert off[i] + paired.get(tag, 0) == together[i]
    assert sum(together.values()) == pair(get("marked_double", "four classes"), -4)
    distinct = read("marked_distinct")
    check = {int(s[1]): tuple(map(int, s[3:8:2])) for s in distinct if s[0] == "checks"}
    census(check)
    raw = Counter()
    counts = Counter()
    tags = set()
    for s in distinct:
        if s[0] != "part":
            continue
        tag = s[1]
        key = int(tag[:-1])
        assert (
            tag not in tags
            and int(s[5]) > 0
            and s[6:10] == ["point", "checks", "2", "raw"]
        )
        tags.add(tag)
        _, aut, flag = check[key]
        raw[key] -= F(flag, 4 * aut * int(s[5])) * pair(s)
        counts[key] += int(s[3])
    assert len(tags) == 30 and sum(counts.values()) == 5351703054
    assert dict(raw) == {int(s[1]): pair(s, -4) for s in distinct if s[0] == "class"}
    assert sum(raw.values()) == pair(get("marked_distinct", "ten classes"), -4)
    print("distinct-edge products, monomials", len(tags), sum(counts.values()))
    for file in ("marked_pairs", "marked_double", "marked_distinct"):
        for s in read(file):
            if s[-2] == "sign":
                assert rc.sign(pair(s, -4)) == int(s[-1])
    sectors = [first, sum(prism.values()), sum(together.values()), sum(raw.values())]
    for name, value in zip(
        ("0-10", "prism", "paired", "distinct"), sectors, strict=True
    ):
        assert rc.sign(value) == -1
        report(name, value, 10**26)
    report("34 classes", sum(sectors), 10**26)
    return 384**2 * sum(sectors)


def theta_derivatives(shape):
    """Differentiate all assignments on the soft family before integration."""
    result = [theta.RING.constant(0) for _ in range(3)]
    for order in theta.ORDERS:
        j = 1 + order.index(0)
        (d, a), (dp, ap), (dm, am) = [
            theta.geometry(shape, order, theta.soft_waves(y)) for y in (0, 1, -1)
        ]
        assert not d and not a.pop(j)
        soft = ap.pop(j)
        assert soft == -am.pop(j)
        da = [x - y for x, y in zip(ap, a, strict=True)]
        assert all(x + y == 2 * z for x, y, z in zip(ap, am, a, strict=True))
        pa = prod(a)
        dpa = sum(dx * prod(a[:i] + a[i + 1 :]) for i, dx in enumerate(da))
        assert not (dp + dm) % 2
        d1, d2 = (dp - dm) // 2, (dp + dm) // 2
        e = theta.sign(order) * soft
        ord2 = e * d1 * pa
        ord3 = e * (d1 * dpa + d2 * pa)

        def powers(n, a=a, da=da):
            return sum(x**n for x in a), n * sum(
                x ** (n - 1) * dy for x, dy in zip(a, da, strict=True)
            )

        c2, z2 = powers(2)
        c6, z6 = powers(6)
        c8, z8 = powers(8)
        for i, (v, dv) in enumerate(
            ((c6, z6), (c8, z8), (c2 * c6 - c8, z2 * c6 + c2 * z6 - z8))
        ):
            result[i] += ord3 * v + ord2 * dv
    return [F(str(theta.integral(shape, w))) for w in result]


def solve():
    k7 = aggregate()
    one, two = map(theta_derivatives, theta.SHAPES)
    x, y, z = [384 * (i - j) for i, j in zip(one, two, strict=True)]
    print("soft theta moments", x, y, z)
    q6 = -rc.B3 * x
    q7 = -rc.B4 * y - rc.B3 * z
    assert q6 == F(get("projections", "soft 6 ")[2])
    assert q7 == F(get("projections", "soft 7 ")[2])
    u6 = pair(get("soft_distinct", "u6 "))
    assert 156 * u6 + 384**2 * pair(get("soft_distinct", "34 classes"), -4) == q6
    u7 = (q7 + 6 * u6 - k7) / 210
    assert rc.sign(u7) == 1 and rc.sign(k7) == -1
    report("soft K7", k7)
    report("u7", u7)
    assert (
        43307672109
        < (u7 * 10**20).subs(t, rc.high)
        < (u7 * 10**20).subs(t, rc.low)
        < 43307672110
    )
    share = -10000 * k7 / 210
    assert rc.sign(share - 4632 * u7) == rc.sign(4633 * u7 - share) == 1
    rows = read("projections")
    end = next(i for i, s in enumerate(rows) if s[:2] == ["soft", "7"])
    column = [F(a) - F(b) * u7 - F(c) * u6 for a, b, c in rows[end - 5 : end]]
    assert 2 * 3**5 * column[0] == k7
    for j, c in enumerate(column):
        report("K7 " + str(j), c)
    q, j1, j3 = rc.columns(7)
    assert j1 == rc.jac(1, 15) and j3 == rc.jac(3, 13)
    K = sum(c * b for c, b in zip(column, rc.bases[7], strict=True))
    assert sp.expand(K + u7 * j1 + u6 * j3 - q) == 0
    return u6, u7, k7


if __name__ == "__main__":
    assert __debug__
    solve()
