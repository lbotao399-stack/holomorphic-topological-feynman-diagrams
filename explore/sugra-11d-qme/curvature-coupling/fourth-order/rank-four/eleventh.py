"""Reconstruct and test the 223-coefficient restricted eleven-input scalar."""

import json
import random
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
base = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path.insert(0, str(base))
import rank_four as r

DATA = json.loads((HERE / "eleventh.json").read_text())
L = DATA["left"]
R = DATA["right"]
pairs = DATA["pairs"]
coefficients = list(map(Fraction, DATA["coefficients"]))
E = sorted(combinations(range(11), 4), key=lambda x: sum(1 << k for k in x))


def check_masks():
    assert len(pairs) == len(coefficients) == 223
    for left, right in pairs:
        powers = [0] * 11
        for marks, labels in [
            (L[left], (0, 1, 2, 3, 4, 5)),
            (R[right], (0, 1, 6, 7, 8, 9, 10)),
        ]:
            assert len(marks) == 4
            for m in marks:
                assert 0 < m < 1 << len(labels) and m.bit_count() == 4
                for j, x in enumerate(labels):
                    powers[x] += (m >> j) & 1
        assert sum(powers) == 32 and min(powers) >= 2


def points(seed):
    rng = random.Random(seed)
    while True:
        p = [tuple(rng.randint(-1, 1) for _ in range(4)) for _ in range(11)]
        p.append(r.minus(r.plus(p)))
        if any(not any(z) for z in p) or max(map(abs, p[-1])) > 1:
            continue
        if (
            len(set(p) | set(map(r.minus, p))) != 24
            or flint.fmpz_mat(p[:2]).rank() != 2
        ):
            continue
        if max(abs(r.det(t)) for t in combinations(p, 4)) > 8:
            continue
        return tuple(p)


def read_values(exe, ps):
    args = [x for p in ps for i, j, x in r.merges(p)]
    lines = []
    for book in (L, R, pairs):
        lines.append(str(len(book)))
        lines.extend(" ".join(map(str, row)) for row in book)
    lines.append(str(len(args)))
    height = 0
    for p in args:
        row = [r.det(tuple(p[i] for i in edge)) for edge in E]
        height = max(height, max(map(abs, row)))
        lines.append(" ".join(map(str, row)))
    assert height <= 64
    print(
        "profiles", len(ps), "mergers", len(args), "maximum minor", height, flush=True
    )
    raw = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    rows = [list(map(int, row.split())) for row in raw.splitlines()]
    assert len(rows) == len(args) and all(len(row) == 223 for row in rows)
    return rows


def equations(p, vals):
    args = [x for i, j, x in r.merges(p)]
    columns = []
    for col in zip(*vals):
        by = dict(zip(args, col))
        columns.append(r.modulo(p, r.derivative(p, by.__getitem__)))
    one, two = r.diagnose(p)
    target = [-x + y / 2 for x, y in zip(r.modulo(p, one), r.modulo(p, two))]
    for row in zip(*columns, target):
        mult = lcm(*(z.denominator for z in row))
        yield [int(x * mult) for x in row]


def fit(exe):
    ps = [points(1112 + k) for k in range(11)]
    vals = read_values(exe, ps)
    rows = []
    for j, p in enumerate(ps):
        rows.extend(equations(p, vals[j * 66 : j * 66 + 66]))
    h = flint.fmpz_mat(rows)
    R0, den, rank = h.rref()
    assert rank == 223
    assert all(R0[i, j] == den * (i == j) for i in range(223) for j in range(223))
    answer = [Fraction(int(R0[i, 223]), int(den)) for i in range(223)]
    assert answer == coefficients
    common = lcm(*(x.denominator for x in answer))
    vec = flint.fmpz_mat([[int(x * common)] for x in answer] + [[-common]])
    assert (h * vec).is_zero()
    print(
        "rows",
        len(rows),
        "coefficient and augmented ranks",
        rank,
        "common denominator",
        common,
        flush=True,
    )


def check_waves(exe):
    for line in (base / "seven_plane.log").read_text().splitlines():
        w = json.loads(line)
        p = tuple(tuple(z[:4]) for z, u in w["waves"])
        args = [x for i, j, x in r.merges(p)]
        vals = read_values(exe, [p])
        answers = dict(zip(args, (r.dot(coefficients, row) for row in vals)))
        result = r.derivative(p, answers.__getitem__)
        one, two = r.diagnose(p)
        assert all(
            x == -y + z / 2
            for x, y, z in zip(r.modulo(p, result), r.modulo(p, one), r.modulo(p, two))
        )
        v = r.evaluate(w["waves"], result)
        print("independent seed", w["seed"], "boundary response", v, flush=True)
        assert (
            v
            == {149: Fraction(-296699052764, 175), 190: Fraction(-1007718111712, 175)}[
                w["seed"]
            ]
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact assertions")
    check_masks()
    with tempfile.TemporaryDirectory() as build:
        r.executable = Path(build) / "ninth"
        exe = Path(build) / "eleventh"
        for target, src in (
            (r.executable, base / "ninth.cpp"),
            (exe, HERE / "eleventh.cpp"),
        ):
            subprocess.run(
                ["clang++", "-std=c++17", "-O3", src, "-o", target], check=True
            )
        fit(exe)
        check_waves(exe)
