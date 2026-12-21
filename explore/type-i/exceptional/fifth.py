"""Order-five E8 colour comparison and highest-weight minors."""

import os
import subprocess
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from characters import denominator, parts, trace
from fourth import cyclic, metric, pbw, roots, split

P = 1009


@cache
def schur(a, b, p):
    """Jacobi-Trudi on the free Lie alphabet."""
    return sum(
        pbw(x)[a] * pbw(y)[b] - pbw(x)[a + 1] * pbw(y)[b - 1] for x, y in split(p)
    )


def action(a, b, p):
    return schur(a, b, p[1:]) if p and p[0] == 1 else 0


@cache
def generators(p):
    x = sum(cyclic(q, p) for q in (8, 12, 14))
    y = sum(schur(a, b, p) - action(a, b, p) for a, b in ((6, 6), (10, 4)))
    return int(not p) + x + y


@cache
def power_sum(p):
    """Multiply by one power sum at a time in the alternating numerator."""
    if not p:
        return {(): 1}
    n = sum(p)
    m = p[0]
    out = Counter()
    for shape, x in power_sum(p[1:]).items():
        r = [(shape[i] if i < len(shape) else 0) - i for i in range(n)]
        for i in range(len(shape) + m):
            value = r[i] + m
            if value in r:
                continue
            j = i
            while j > 0 and r[j - 1] < value:
                j -= 1
            s = r[:j] + [value] + r[j:i] + r[i + 1 :]
            label = tuple(z + l for l, z in enumerate(s) if z + l)
            assert sum(label) == n and sorted(label, reverse=True) == list(label)
            out[label] += (-1) ** (i - j) * x
    return {k: v for k, v in out.items() if v}


def colour():
    print("length, cycle types, invariants, image, complement")
    for n in range(14, 16):
        cases = 0
        for p in parts(n):
            value = sum(metric(x) * generators(y) for x, y in split(p)) * denominator(p)
            diff = power_sum(p).get((5, 5, 5), 0)
            assert trace(p) == value + diff
            if p == (1,) * n:
                row = (trace(p), int(value), diff)
            cases += 1
        print(n, cases, *row)


def multiplicities():
    target = {}
    for kind, lengths in [("A", range(13, 17)), ("D", range(14, 16))]:
        for n in lengths:
            out = Counter()
            for p in parts(n):
                a = action(6, 6, p)
                c = a if kind == "A" else schur(6, 6, p) - a
                if c:
                    for shape, x in power_sum(p).items():
                        out[shape] += c * x
            assert all(x >= 0 and F(x).denominator == 1 for x in out.values())
            print(
                kind,
                "length",
                n,
                "shapes",
                len(+out),
                "sum of multiplicities",
                int(sum(out.values())),
            )
            for shape, x in (+out).items():
                target[kind, "".join(format(j, "x") for j in shape)] = int(x)
    return target


def monomials(i, j, lo=(0, 0)):
    """Products of even power sums with bidegree (i,j)."""
    if i + j == 0:
        yield ()
        return
    for a, b in product(range(i + 1), range(j + 1)):
        if (a, b) >= lo and a + b and not (a + b) % 2:
            for tail in monomials(i - a, j - b, (a, b)):
                yield ((a, b), *tail)


def projection():
    r = roots()
    q = r @ r.T // 4
    norm = q**2 + np.maximum(-q, 0) @ np.maximum(q, 0)
    basis = list(monomials(6, 6))
    assert len(basis) == 78

    def value(x, y):
        a, b = r @ x % P, r @ y % P
        w = (np.outer(a, b) - np.outer(b, a)) % P
        return int((norm * ((w**3 % P) ** 2)).sum()) * pow(2**14, -1, P) % P

    u = 51
    table = []
    for _ in range(83):
        sample = []
        for _ in range(16):
            u = (1664525 * u + 1013904223) % (1 << 32)
            sample.append((u >> 8) % P)
        x, y = np.array(sample, dtype=np.int64).reshape(2, 8)
        s = np.array([-1] + [1] * 7)
        f = (value(x, y) + value(s * x, s * y)) * pow(2, -1, P) % P
        h = {
            (a, b): sum(pow(int(i), a, P) * pow(int(j), b, P) for i, j in zip(x, y)) % P
            for a, b in product(range(7), range(7))
            if not (a + b) % 2
        }
        table.append([prod(h[k] for k in t) % P for t in basis] + [f])
    T = np.array(table, dtype=np.int64)
    for i in range(len(basis)):
        j = i + int(np.flatnonzero(T[i:, i])[0])
        T[[i, j]] = T[[j, i]]
        v = T[i] * pow(int(T[i, i]), -1, P) % P
        T = (T - T[:, i, None] * v) % P
        T[i] = v
    assert not np.any(T[len(basis) :])
    c = dict(zip(basis, map(int, T[: len(basis), -1])))
    rows = [((0, 6), (6, 0)), ((0, 2), (0, 4), (6, 0)), ((0, 4), (2, 2), (4, 0))]
    assert [c[row] for row in rows] == [299, 383, 766]
    for row in rows:
        print("power sums", row, "coefficient mod", P, c[row])


def verify(target):
    data = (HERE / "fifth.txt").read_text()
    for line in data.splitlines():
        kind, shape, count, *cols = line.split()
        assert len(cols) == int(count) == target[kind, shape]
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "minors"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                HERE / "fifth.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        results = subprocess.check_output([exe], input=data, text=True)
    print("map, shape, size, determinant mod", P)
    for row in results.splitlines():
        kind, shape, count, det = row.split()
        assert target.pop((kind, shape)) == int(count)
        assert 0 < int(det) < P
        print(row)
    assert not target


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    colour()
    projection()
    verify(multiplicities())
