"""Exact complete-period upper bounds from sequential Hölder."""

import json
import subprocess
import sys
from bisect import bisect_left, bisect_right
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import networkx as nx

here = Path(__file__).resolve().parent
N = 1 << 16
B = 1 << 48


def constants():
    # Bound 2^(1/N) by 16 rounds of directed square roots.
    a = b = 2 * B
    for _ in range(16):
        a = isqrt(a * B)
        b = isqrt(b * B) + 1
    low = [B]
    high = [B]
    for _ in range(N):
        low.append(low[-1] * a // B)
        high.append((high[-1] * b + B - 1) // B)
    assert low[-1] <= 2 * B <= high[-1]
    answers = []
    for i in range(N):
        l = bisect_right(high, (N + i) * (B // N)) - 1
        r = min(N, bisect_left(low, (N + i + 1) * (B // N)))
        assert 0 <= l < r <= N and r - l <= 4
        answers.extend([l, r, high[i]])
    g = 2 * sum(Fraction(1, j * 3**j) for j in range(1, 32, 2))
    return [-(-N * g.denominator // (12 * g.numerator)), *answers]


def payload(item, numerics):
    cube = item["placement"] < 200
    edges = [
        (0, 5),
        (0, 6),
        (0, 7),
        (1, 4),
        (1, 6),
        (1, 7),
        (2, 4),
        (2, 5),
        (2, 7),
        (3, 4),
        (3, 5),
        (3, 6),
    ]
    if not cube:
        edges[6], edges[11] = (2, 3), (4, 6)
    graph = [
        sum(1 << i for i in S)
        for S in combinations(range(12), 5)
        if nx.is_tree(nx.Graph(e for i, e in enumerate(edges) if i not in S))
    ]
    assert len(graph) == (384 if cube else 336)
    orders = [
        [4, 7, 2, 5, 8, 3, 6, 1, 0, 11, 10, 9],
        [4, 7, 2, 0, 1, 10, 11, 3, 6, 5, 8, 9],
        [4, 7, 2, 5, 8, 0, 1, 3, 6, 11, 10, 9],
        [4, 7, 0, 1, 5, 8, 2, 9, 10, 11, 3, 6],
        [2, 4, 7, 9, 3, 6, 10, 11, 5, 8, 0, 1],
    ]
    rng = Random(4297)
    for _ in range(40):
        orders.append(rng.sample(range(12), 12))
    assert all(sorted(order) == list(range(12)) for order in orders)
    section = item.get("section", 1)
    M = item.get("markers", [0, 10, 11] if item["placement"] == 97 else [2, 7, 8])
    assert section not in M and item["distinguished"] in M
    mark = [2 + 2 * (i in M) + (i == item["distinguished"]) for i in range(12)]
    data = [
        len(graph),
        len(orders),
        *graph,
        *(x for row in orders for x in row),
        section,
        *mark,
    ]
    return (" ".join(map(str, data)) + " ").encode() + numerics


def run(exe, source, item, numerics):
    assert sha256(source.read_bytes()).hexdigest() == item["digest"]
    raw = subprocess.check_output(
        [str(exe), str(source)], input=payload(item, numerics)
    )
    terms, hi, lo = map(int, raw.split())
    assert terms == item["terms"]
    val = (hi << 64) + lo
    # Outward round to a stable decimal threshold.
    upper = -(-val * 10**11 // (1596672000 << 100))
    return dict(placement=item["placement"], terms=terms, upper11=upper)


def main(tri, cube=None):
    numerics = (" ".join(map(str, constants())) + "\n").encode()
    rows = []
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "solver"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fopenmp",
                "-ffp-contract=off",
                str(here / "holder.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for name in ["triangle", "cube"]:
            if name == "cube" and cube is None:
                continue
            inputs = json.loads((here / (name + "_sign.json")).read_text())[
                "placements"
            ]
            for i, item in enumerate(inputs):
                j = item["placement"]
                if cube is None and j not in (232, 295):
                    continue
                source = (
                    tri / str(j) / "full-0.bin"
                    if name == "triangle"
                    else cube / f"cube-sign-{i}.bin"
                )
                row = run(exe, source, item, numerics)
                print(row, file=sys.stderr, flush=True)
                rows.append(row)
    return rows


if __name__ == "__main__":
    print(json.dumps(main(*map(Path, sys.argv[1:])), indent=2))
