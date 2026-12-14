"""All current components from a single histogram list per historical wheel."""

from pathlib import Path
from fractions import Fraction as Q
import argparse, gzip, json, subprocess, sys, tempfile
from functools import cache
from math import lcm, factorial
from hashlib import sha256

import numpy as np
from channels import cotrees
from moments import First, inputs, setup, gi, HERE, complete
from split_rule import Split
from wheel_terms import period, WheelReduction


def binary(path):
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            str(HERE / "histogram.cpp"),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(path),
        ],
        check=True,
    )


@cache
def entry(h):
    digits = []
    while h:
        h, d = divmod(h, 6)
        digits.append(d)
    assert 1 <= len(digits) <= 8 and digits[0] and digits[-1]
    return period(9, tuple(digits))


def send(cp, wheel, X, A, trees, weights):
    def line(*row):
        print(*row, file=cp.stdin)

    line(len(wheel.order) // 2, len(X), len(trees))
    for move, i, j in wheel.moves:
        line(int(move == "parallel"), i, j)
    line(*wheel.order)
    for T, rows in trees:
        line(*T)
    for x, c in zip(X, A, strict=True):
        line(*x, *c)
    cp.stdin.flush()
    count = int(cp.stdout.readline())
    ids = list(map(int, cp.stdout.readline().split()))
    assert len(ids) == count and ids == sorted(set(ids))
    print("Histograms", count, file=sys.stderr, flush=True)
    den = 1
    for i in ids:
        for w, c in entry(i):
            assert w in weights
            den = lcm(den, c.denominator)
    vals = [[int(dict(entry(i)).get(w, 0) * den) for w in weights] for i in ids]
    limit = (
        int(np.max(np.abs(A)))
        * len(X)
        * 5040**10
        * max(abs(j) for row in vals for j in row)
    )
    bits = limit.bit_length() + 1
    base = 2**bits
    for row in vals:
        line(sum(v << (k * bits) for k, v in enumerate(row)))
    cp.stdin.close()

    def decoded(x):
        result = []
        for _ in weights:
            y = (x + base // 2) % base - base // 2
            assert abs(y) <= limit
            result.append(y)
            x = (x - y) // base
        assert x == 0
        return result

    blocks = []
    for _ in trees:
        blocks.append([decoded(int(cp.stdout.readline())) for k in range(7)])
    assert not cp.stdout.read().strip()
    if cp.wait():
        raise RuntimeError("integer contraction failed")
    return (
        np.array(blocks, dtype=object),
        den * 5040 ** len(wheel.moves),
        dict(
            histograms=count,
            orbit_sha256=sha256(json.dumps(ids).encode()).hexdigest(),
            bits=bits,
        ),
    )


def calculate(index, r, folder, exe):
    g = gi.GeometricPlan(r)
    p = folder / str(index)
    header = json.loads((p / "header.json").read_text())
    s = Split(r, 1) if header["nodes"] in (471, 441, 343) else First(r, 1)
    for k, v in json.loads(json.dumps(setup(r, g, s))).items():
        assert header[k] == v
    raw = gzip.decompress((p / "all.txt.gz").read_bytes())
    assert sha256(raw).hexdigest() == header["numerator_sha256"]
    cols = np.array(
        [list(map(int, row.split())) for row in raw.splitlines()], dtype=object
    )
    assert cols.shape == (len(g.indices), 7) and np.max(np.abs(cols)) <= int(
        header["bound"]
    )
    active = np.any(cols != 0, axis=1)
    powers = g.plan.period_powers(g.exponents[g.indices[active]])
    A = cols[active]
    del cols, raw
    wheel = WheelReduction(g.plan.core_edges)
    n = len(wheel.order) // 2
    assert 3 <= n <= 5 and len(wheel.moves) == 10 - 2 * n
    trees = list(cotrees(r, s))
    assert len(trees) == g.plan.core_spanning_trees
    weights = [0] + list(range(3, 2 * n - 2, 2))
    assert len(weights) == n - 1
    legacy = json.loads((HERE.parent / "kernels.json").read_text())[index]
    assert legacy["index"] == index and legacy["original_edges"] == list(
        map(list, r.G.edges)
    )
    assert legacy["full_balanced_sources"] == [
        list(map(int, u)) for u in r.full_sources
    ]
    assert legacy["core"] == wheel.core
    with subprocess.Popen(
        [exe], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as cp:
        J, scale, report = send(cp, wheel, powers, A, trees, weights)
    bare = [Q(legacy["channels"][str(w)]) for w in weights]
    D = scale * header["denominator"]
    assert [Q(v, D) for v in J[:, 0, :].sum(axis=0)] == bare
    Z = sum(rows.reshape(15, 7) @ V for (_, rows), V in zip(trees, J, strict=True))
    correction = np.array(r.C, dtype=np.int64).astype(object).T @ Z.reshape(
        5, 3 * len(weights)
    )
    Y = [
        [
            [
                c * int(r.y0[e][h]) - Q(int(correction[e, h * len(weights) + j]), D)
                for j, c in enumerate(bare)
            ]
            for h in range(3)
        ]
        for e in range(16)
    ]
    for v, src in enumerate(r.full_sources):
        for h in range(3):
            for j in range(len(weights)):
                assert (
                    sum(
                        (int(v == a) - int(v == b)) * Y[e][h][j]
                        for e, (a, b) in enumerate(r.G.edges)
                    )
                    == int(src[h]) * bare[j]
                )
    # Channels above the allowed star count must vanish in these coordinates.
    count = {"B": 0, "R1": 1, "R2": 2, "R3": 3}[legacy["classification"]]
    assert all(not c for row in Y for pair in row for c in pair[count + 1 :])
    return dict(
        index=index,
        header=header,
        terms=len(A),
        cotrees=len(trees),
        weights=weights,
        scale=scale,
        report=report,
        contraction_sha256=sha256(json.dumps(J.tolist()).encode()).hexdigest(),
        bare=list(map(str, bare)),
        all_currents=[[list(map(str, pair)) for pair in row] for row in Y],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("index", nargs="+", type=int)
    args = parser.parse_args()
    original = inputs()
    result = []
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "histogram"
        binary(exe)
        for i in args.index:
            print("Reading", i, file=sys.stderr, flush=True)
            r = complete.SeriesReduction(*original[i])
            row = calculate(i, r, args.folder, exe)
            print(i, row["terms"], row["bare"], file=sys.stderr, flush=True)
            result.append(row)
            target = args.folder / str(i) / "wheel.json"
            if target.exists():
                assert row == json.loads(target.read_text())
            else:
                tmp = target.with_suffix(".tmp")
                tmp.write_text(json.dumps(row, indent=1) + "\n")
                tmp.replace(target)
    print(json.dumps(result, indent=1))
