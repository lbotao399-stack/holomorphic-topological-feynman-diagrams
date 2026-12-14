"""Independent direct-pair lifting and common-label tests by eliminating a high pivot."""

from importlib import import_module
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z
import sys, json

u = import_module("2026-12-13-z5-extra")
m = u.m
v = import_module("2026-12-13-z5-112")
slots = [18, 19, 20, 21, 22, 23, 36, 37, 38, 39, 40, 41, 45, 46]
u.SLOTS[87] = slots


def primitive(row):
    a = lcm(*(int(c.q) for c in row))
    b = [int(c * a) for c in row]
    g = gcd(*b) or 1
    return [x // g for x in b]


def read(f):
    return json.loads((m.base.BULK / f).read_bytes())


def classes(target):
    charts = [read(f"current_{i}.json") for i in [87, 112]]
    K = [u.vector(d["bare"])[:3] for d in charts]

    def L(row):
        a, b, c = [M(K + [u.vector(v)[:3]]).det() for v in row]
        d = u.vector(row[0])[4]
        assert not any(u.vector(v)[4] for v in row[1:])
        return primitive([a, b, c, d])

    blocks = [[L(row) for row in d["currents"]] for d in charts]

    def cut(i, B):
        links = list(range(12))
        for j, (a, b) in enumerate(m.base.DATA[i]["edges"]):
            if j in B:
                continue
            k, h = links[a], links[b]
            links = [h if x == k else x for x in links]
        return len(set(links[8:])) == 4

    # Eliminate the high column by an actual measured pivot.
    def rows(block, B):
        chosen = [block[e] for e in B]
        pivot = next((r for r in chosen if r[3]), None)
        if not pivot:
            return None
        return [r[1:3] for r in chosen], [
            [pivot[3] * r[i] - r[3] * pivot[i] for i in range(3)] for r in chosen
        ]

    def good(V, H):
        return Z(V).rank() == 2 and Z(H).rank() == Z(H + [[1, 0, 0]]).rank()

    common = set()
    apart = set()
    cutsets = set()
    for r in range(1, 17):
        for B in combinations(range(16), r):
            h = sum(1 << e for e in B)
            if cut(87, B) and cut(112, B):
                cutsets.add(h)
            if r < 3:
                continue
            if any((h ^ (1 << e)) in apart for e in B):
                apart.add(h)
                common.add(h)
                continue
            data = [rows(block, B) for block in blocks]
            if None in data:
                continue
            if any((h ^ (1 << e)) in common for e in B) or good(
                *[x + y for x, y in zip(*data)]
            ):
                common.add(h)
                if any(good(*q) for q in data):
                    apart.add(h)
    answers = {}
    for name, passing in [("common", common), ("separate", apart)]:
        answers[name] = {}
        for mode, h in [("plain", passing), ("cut", passing & cutsets)]:
            order = sorted(h, key=lambda x: (x.bit_count(), x))
            assert m.digest(order) == target[name][mode]["digest"]
            answers[name][mode] = [len(h), order[0]]
    return answers


def check(primary, quadratic):
    data = read("z5_87.json")
    c = u.check(87, *primary)
    chart, planes = quadratic
    for s, i, raw, p in zip(v.pair, data["rows"], chart["slots"], planes, strict=True):
        assert s == i["slot"] == raw["slot"] == p["slot"]
        assert i["scalar_sha256"] == raw["digest"] and i["plane_sha256"] == p["digest"]
        assert i["channels"] == p["euler"]["channels"]
    first = read("current_87.json")
    basis = geometry(first, planes, data)
    prior = read("z5_112.json")
    assert M(
        [list(map(Q, block["transverse"][:2])) for block in (data, prior)]
    ).det() == Q(data["contrast"])
    return dict(
        primary=c,
        square=dict(chart=chart, planes=planes),
        geometry=basis,
        labels=classes(data["paired"]),
    )


def run(root):
    f = root / "htf87"
    g = root / "htfsq87"
    bank = m.base.calibrate()
    return check(
        (m.verify_scalar(f, 87, slots), [m.verify_one(f, s, bank) for s in slots]),
        (u.diff.verify_scalar(g, 87), [m.verify_one(g, s, bank) for s in v.pair]),
    )


def geometry(first, pairs, expected):
    K = u.vector(first["bare"])
    X = [[u.vector(v) for v in e] for e in first["currents"]]
    assert K[0] and K[3:] == [0, 0]
    for t in range(3):
        assert X[11][t] == [z - int(t == 2) * k for z, k in zip(X[15][t], K)]
        assert X[14][t] == [-z + k for z, k in zip(X[15][t], K)]
    assert X[15][2] == [Q(3, 8) * k for k in K]
    high = [i for i, e in enumerate(X) if any(z for v in e for z in v[3:])]
    assert high == expected["high"]
    W = M([v[3:] for e in X for v in e])
    assert W.rank() == 1 and all(not any(v[3:]) for e in X for v in e[1:])
    a, b = X[high[0]][0][3:]
    assert a / b == Q(expected["ratio"])
    # Test all triples of columns at six directions, retaining K as one of the rows.
    low = [i for i in range(16) if i not in high]

    def determinant(i, j, p, q):
        def response(k):
            return [s + p * t + q * v for s, t, v in zip(*X[k])][:3]

        return M([K[:3], response(i), response(j)]).det()

    def cert(S):
        return M(
            [
                [determinant(i, j, p, q) for i, j in combinations(S, 2)]
                for p in range(3)
                for q in range(3 - p)
            ]
        ).det()

    valid = [list(S) for S in combinations(low, 4) if cert(S)]
    assert expected["basis"] in valid
    C, D, E = [u.vector(row["euler"]["channels"])[3:] for row in pairs]
    A = [(b * v - a * w) / b for v, w in (C, D, E)]
    assert E == [0, 0] and list(map(str, A)) == expected["transverse"]
    assert -A[0] / (2 * A[1]) == Q(638027, 486406)
    return dict(
        supports=len(valid),
        basis=valid[-1],
        determinant=str(cert(valid[-1])),
        transverse=list(map(str, A)),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
