"""Independent strict coefficient check. Only the input masks and seeds are read."""

import ast
import random
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

from flint import fmpz_mat

source = Path(__file__).resolve().with_name("three-plane.py")
tables = {
    a.targets[0].id: ast.literal_eval(a.value)
    for a in ast.parse(source.read_text()).body
    if isinstance(a, ast.Assign)
    and isinstance(a.targets[0], ast.Name)
    and a.targets[0].id in ("patterns", "probes")
}


def parity(seq):
    return (-1) ** sum(x > y for x, y in combinations(seq, 2))


def tracefactor():
    rows = []
    for j in range(3):
        for i in range(3):
            if i == j == 2:
                continue
            r = [(i, j, 1)]
            if i == j:
                r.append((2, 2, -1))
            rows.append(r)

    def trace(seq):
        return sum(
            prod(v[2] for v in data)
            for data in product(*(rows[i] for i in seq))
            if all(x[1] == y[0] for x, y in zip(data, data[1:] + data[:1]))
        )

    @cache
    def t(seq):
        return trace(seq)

    return sum(parity(p) * t(p[:3]) * t(p[3:]) for p in permutations(range(8)))


def inputwaves(seed, marks):
    rng = random.Random(seed)
    q = [[1, *(rng.randint(-2, 2) for a in range(4))] for i in range(9)]
    v = [[-q[i][2], 0, 1] if i in marks else [-q[i][1], 1, 0] for i in range(9)]
    return q, v


def polyadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def polymul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def dot(a, x):
    return sum(i * j for i, j in zip(a, x))


def scalar(a, b):
    return [a * x for x in b]


def matrix(v, q):
    return [i * j for j in q[:3] for i in v][:8]


def symbols():
    for spec, cols in tables["patterns"].items():
        for col in cols:
            orbit = Counter()
            allowed = [
                tuple(t for t in range(8) if spec[t] == s) for s in sorted(set(spec))
            ]
            for block in product(*(permutations(group) for group in allowed)):
                order = sum(block, ())
                moved = [tuple(order[i] for i in range(8) if m >> i & 1) for m in col]
                orbit[tuple(sorted(tuple(sorted(s)) for s in moved))] += prod(
                    parity(s) for s in moved
                )
            yield spec, [(key, n) for key, n in orbit.items() if n]


def entry(row, bank):
    word, seed, marks = row
    q, v = inputwaves(seed, marks)
    result = [0] * len(bank)
    for i, j in combinations(range(9), 2):
        rest = [s for s in range(9) if s not in (i, j)]
        fused = int(word[i]) + int(word[j])
        order = sorted([i, *rest], key=lambda s: fused if s == i else int(word[s]))
        key = "".join(str(fused) if s == i else word[s] for s in order)
        if not any(key == k for k, c in bank):
            continue
        v0 = scalar(dot(q[j], v[i]), v[j])
        v1 = scalar(-dot(q[i], v[j]), v[i])
        coeffs = [
            matrix(v0, q[j]),
            polyadd(matrix(v1, q[j]), matrix(v0, q[i])),
            matrix(v1, q[i]),
        ]
        delta = [
            int(fmpz_mat([z] + [matrix(v[l], q[l]) for l in rest]).det())
            for z in coeffs
        ]
        if not any(delta):
            continue

        @cache
        def det(sub, order=order, i=i, j=j):
            slots = [order[t] for t in sub]
            return [
                int(fmpz_mat([q[p if s == i else s][: len(sub)] for s in slots]).det())
                for p in ((j, i) if i in slots else (j,))
            ]

        for c, (k, orbit) in enumerate(bank):
            if key != k:
                continue
            for terms, mult in orbit:
                poly = delta
                for sub in terms:
                    poly = polymul(poly, det(sub))
                result[c] += mult * (-1) ** (i + j) * poly[int(word[i]) + 1]
    return result


if __name__ == "__main__":
    print("direct sparse alternating trace", tracefactor(), flush=True)
    bank = list(symbols())
    print("terms", [len(orbit) for k, orbit in bank], flush=True)
    rows = [entry(r, bank) for r in tables["probes"]]
    det = fmpz_mat(rows).det()
    print("strict coefficient determinant", det)
    print("residues", det % 17, det % 251)
    log = (source.parent / "three-plane.log").read_text().splitlines()[12:28]
    assert [[x % 17 for x in row] for row in rows] == [
        list(map(int, line.split()[3:])) for line in log
    ]
