"""Lift all rank-four scalars to the eleven-input Ward space."""

import json
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import eleventh as e

r = e.r

seeds = json.loads((HERE / "lift.json").read_text())
axes = list(combinations(range(4), 2))
unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]
soft = (unit[0], unit[1], (-1, -1, -4, -4), *(unit[2],) * 4, *(unit[3],) * 4)


def parity(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


def beta(i):
    # Input p = e^i. Retain only terms modulo that covector.
    result = Counter()
    for a, (j, k) in enumerate(axes):
        if i in (j, k):
            continue
        v = next(h for h in range(4) if h not in (j, k, i))
        x = parity((v, j, k, i))
        for b, (l, m) in enumerate(axes):
            if b == a or v not in (l, m):
                continue
            q = m if l == v else l
            if q == i:
                continue
            result[q, min(a, b), max(a, b)] += (
                x * (1 if l == v else -1) * (1 if a > b else -1)
            )
    return {key: Fraction(val, 2) for key, val in result.items() if val}


def cyclic():
    terms = Counter()
    for v in product(*(beta(i).items() for i in range(3))):
        indices = tuple(q for (q, a, b), s in v)
        seq = tuple(x for (q, a, b), s in v for x in (a, b))
        if len(set(seq)) == 6:
            terms[indices] += parity(seq) * v[0][1] * v[1][1] * v[2][1]
    assert dict(terms) == {(1, 2, 0): -1, (2, 0, 1): -1}
    print("cyclic coefficients", terms[1, 2, 0], terms[2, 0, 1], flush=True)


def expand(row, t):
    assert len(row) == 8 and list(map(len, row)) == [3] * 3 + [4] * 5
    counts = Counter(j for mark in row for j in mark)
    assert sorted(counts) == list(range(11)) and min(counts.values()) >= 2
    assert sorted(
        [j for mark in row[:3] for j in mark[:2]] + [m[0] for m in row[3:]]
    ) == list(range(11))
    for direction in (1, 2):
        for bits in product((0, 1), repeat=3):
            edges = [
                (*row[i], row[(i + direction) % 3][bits[i]]) for i in range(3)
            ] + row[3:]
            if any(len(set(v)) < 4 for v in edges):
                continue
            if t == 2:
                groups = [edges[4:], edges[:4]]
                labels = [(0, 1, 2, 3, 4, 5), (0, 1, 6, 7, 8, 9, 10)]
            else:
                groups = [[edges[i] for i in h] for h in [(0, 1, 3, 4), (2, 5, 6, 7)]]
                sets = [{j for mark in g for j in mark} for g in groups]
                both = sets[0] & sets[1]
                assert len(both) == 3
                labels = [tuple(sorted(both) + sorted(h - both)) for h in sets]
            assert list(map(len, labels)) == [t + 4, 7]
            sign = (-1) ** sum(bits)
            sides = []
            for group, lab in zip(groups, labels):
                marks = []
                for mark in group:
                    order = tuple(lab.index(i) for i in mark)
                    sign *= parity(order)
                    marks.append(sum(1 << i for i in order))
                sides.append(tuple(sorted(marks)))
            yield *sides, sign


def values(exe, t, seeds, ps):
    X, Y, C = {}, {}, {}
    weights = []
    for row in seeds:
        v = Counter()
        for a, b, sign in expand(row, t):
            i = X.setdefault(a, len(X))
            j = Y.setdefault(b, len(Y))
            v[C.setdefault((i, j), len(C))] += sign
        weights.append(v)
    data = [str(t)]
    for book in X, Y, C:
        data.append(str(len(book)))
        data.extend(" ".join(map(str, v)) for v in book)
    data.append(str(len(ps)))
    for p in ps:
        data.append(
            " ".join(str(r.det(tuple(p[i] for i in edge)) % 127) for edge in e.E)
        )
    raw = subprocess.check_output([exe], input=("\n".join(data) + "\n").encode())
    d = [list(map(int, row.split())) for row in raw.splitlines()]
    assert len(d) == len(ps) and all(len(z) == len(C) for z in d)
    return [[sum(s * z[k] for k, s in v.items()) % 127 for v in weights] for z in d]


def minor(exe):
    assert len(seeds) == 222
    ps = [r.points(11, 1100 + i) for i in range(222)] + [soft]
    X = values(exe, 2, seeds[:221], ps)
    Y = values(exe, 3, seeds[221:], ps)
    m = [a + b for a, b in zip(X, Y)]
    assert not any(m[-1])
    d = int(flint.nmod_mat(m[:-1], 127).det())
    print("product rank", 222, "minor mod 127", d, flush=True)
    assert d == 91


def soft_check(exe):
    lines = []
    for book in e.L, e.R, e.pairs:
        lines.append(str(len(book)))
        lines.extend(" ".join(map(str, t)) for t in book)
    assert not any(r.plus(soft))
    vals = [r.det(tuple(soft[i] for i in edge)) for edge in e.E]
    assert max(map(abs, vals)) <= 64
    lines.extend(["1", " ".join(map(str, vals))])
    out = subprocess.check_output([exe], input=("\n".join(lines) + "\n").encode())
    responses = list(map(int, out.split()))
    assert len(responses) == 223
    value = r.dot(e.coefficients, responses)
    print("eight soft value", value, flush=True)
    assert value == Fraction(-72, 35)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact assertions")
    cyclic()
    with tempfile.TemporaryDirectory() as build:
        for file, check in [("eleventh", soft_check), ("lift", minor)]:
            exe = Path(build) / file
            subprocess.run(
                ["clang++", "-std=c++17", "-O3", HERE / (file + ".cpp"), "-o", exe],
                check=True,
            )
            check(exe)
