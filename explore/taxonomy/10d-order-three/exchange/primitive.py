"""Reconstruct a positive counterterm for the complete sl2 zeta(3) term."""

import json
import random
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from sympy import Matrix, Rational

from project import HERE, waves

BASIS = HERE.parent / "sl2/cohomology"
sys.path.insert(0, str(BASIS))
from verify import inputs

COLUMNS = [
    [[0, 1, 2, 6, 7], [0, 3, 5, 7, 8], [3, 4, 5, 6, 8]],
    [[0, 3, 5, 7, 8], [1, 2, 3, 5, 7], [4, 5, 6, 7, 8]],
    [[0, 1, 3, 6, 8], [0, 2, 4, 7, 8], [1, 2, 4, 5, 7]],
]


def soft():
    rng = random.Random(2214)
    rows = []
    for _ in range(13):
        marks = [[0] * 5] + [
            [rng.choice((-1, 0, 1)) for _ in range(5)] for _ in range(8)
        ]
        rows.append(marks + [[-sum(t) for t in zip(*marks, strict=True)]])
    return rows


def verify(exe, cols, colors, marks):
    n = len(cols)
    arg = {"arity": 9, "colours": colors, "waves": marks, "minor_products": cols}
    data = " ".join(map(str, inputs(arg)))
    out = subprocess.check_output([exe], input=data, text=True)
    _, _, *values = map(int, out.split())
    return Matrix(n, n, values)


def main():
    for c in COLUMNS:
        assert set().union(*c) == set(range(9))
    test = json.loads((BASIS / "witnesses.json").read_text())[0]
    cols = test["minor_products"]
    with TemporaryDirectory() as d:
        exe = Path(d) / "verify"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-ftrapv", BASIS / "verify.cpp", "-o", exe],
            check=True,
        )
        m = verify(exe, cols, test["colours"], soft())
        assert m.rank() == 10
        print("rank at one zero slot", m.rank(), "out of", m.cols)
        rows = []
        for sign in (0, 1, -1):
            c, p = waves(sign)
            rows.append(verify(exe, COLUMNS, c, [p] * 3)[0, :])
        matrix = Matrix.vstack(*rows)
    print("probe matrix", matrix, "det", matrix.det())
    assert matrix.det()
    records = json.loads((HERE / "residue.json").read_text())
    old = json.loads((HERE.parent / "curvature.json").read_text())
    data = records["graphs"]
    assert [g["index"] for g in data] == list(range(27, 83))
    for g in data:
        assert g["value"][0] == old["graphs"][g["index"]]["value"][1]
    total = Matrix([sum(Rational(g["value"][i]) for g in data) for i in range(3)])
    assert list(map(str, total)) == records["total"]
    print("assignments", *map(sum, zip(*(g["counts"] for g in data), strict=True)))
    print("nonzero", *map(sum, zip(*(g["nonzero"] for g in data), strict=True)))
    print("original determinant checks", sum(g["direct"] for g in data))
    answer = -matrix.inv() * total
    assert total + matrix * answer == Matrix.zeros(3, 1)
    print("zeta probes", *total)
    print("positive counterterm", *answer)


if __name__ == "__main__":
    main()
