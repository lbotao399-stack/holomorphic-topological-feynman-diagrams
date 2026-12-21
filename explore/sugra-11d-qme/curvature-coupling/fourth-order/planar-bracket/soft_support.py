"""Exact support of the cubic soft integrands on three-input graphs.

Run with Python, networkx, python-flint, SymPy and a C++17 compiler.
The optional first argument specifies the repository root.
"""

import os
import subprocess
import sys
import tempfile
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import soft_sites
from soft_core import root

order_six = root / "explore/five-d-cs-costello/order-six"
sys.path.insert(0, str(order_six / "cartan"))
import soft

PRIME = 1000003


def six():
    # Use all marked choices, independently of the Cartan colour weights.
    choices = {}
    rows = {}
    original = soft.load("graphs_10")
    assert len(original) == 4420
    for row in original:
        c = row["core"]
        if c not in choices:
            choices[c] = soft.maps(row["chains"])
        for mark in range(4):
            key, *_rest = next(soft.placements(row["chains"], c, choices[c], mark))
            rows[key] = tuple((p[0], p[-1]) for p in row["chains"])
    assert len(rows) == 2148
    for key, edges in sorted(rows.items()):
        _, E = soft.census.expanded_graph(edges, [x + 1 for x in key[1]], 10)
        yield E


def pieces(E, n):
    # A three-edge cut opposite the extra root contains 2r+1 vertices
    # and 3r internal edges. Its maximal strict subregions are disjoint.
    if n == 6:
        R = [mask for h, mask, r in soft.critical(E)]
    else:
        R = []
        for h in range(1, n):
            for S in combinations(range(2 * n + 1), 2 * h + 1):
                if sum(i in S and j in S for i, j in E) == 3 * h:
                    R.append(sum(1 << i for i in S))
    R.append((1 << (2 * n + 1)) - 1)
    assert all(x & y in (0, x, y) for x, y in combinations(R, 2))
    sizes = []
    for x in R:
        children = [
            z
            for z in R
            if x != z
            and x & z == z
            and not any(z != w != x and w & x == w and w & z == z for w in R)
        ]
        sizes.append(
            (x.bit_count() - 1 - sum(y.bit_count() - 1 for y in children)) // 2
        )
    assert sum(sizes) == n and min(sizes) > 0
    return "".join(map(str, sorted(sizes, reverse=True)))


def compile_worker(path, target):
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            str(path),
            "-o",
            str(target),
        ],
        check=True,
    )


def worker_control(temp):
    # Feed the original 19-edge evaluator a variable source and the same field.
    src = (order_six / "color-spans/values.cpp").read_text().split("int main()")[0]
    for old, new in [
        ("constexpr int prime = 1000000007;", f"constexpr int prime = {PRIME};"),
        (
            "F density(const int *perm) {",
            "int source[4][2];\nF density(const int *perm) {",
        ),
        ("    constexpr int source[4][2]={{1,0},{0,1},{1,1},{-2,-2}};", ""),
    ]:
        assert src.count(old) == 1
        src = src.replace(old, new)
    path = temp / "original.cpp"
    path.write_text(src + (HERE / "soft_control.cpp").read_text())
    compile_worker(path, temp / "original")


def run(temp, n):
    rows = list(six()) if n == 6 else [E for _, E, _ in soft_sites.census()]
    assert len(rows) == (2148 if n == 6 else 34)
    types = [pieces(E, n) for E in rows]
    edges = [" ".join(str(x) for e in E for x in e) for E in rows]
    inputs = "".join(f"{k} {s} {e}\n" for k, (s, e) in enumerate(zip(types, edges)))
    raw = subprocess.run(
        [str(temp / "gauge"), str(n), str(4 if n == 4 else 0)],
        input=inputs,
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    controls = []
    hist = Counter()
    for k, line in enumerate(raw.splitlines()):
        j, typ, v, b, s, ratio, value, *cycle = map(int, line.split())
        assert j == k and str(typ) == types[k]
        assert len(cycle) == 3 * n * n and set(cycle) <= {-1, 0, 1}
        count = sum(2 if h == "2" else 1 for h in types[k]) - 1
        assert (v != 0) == (count < 2)
        assert (b != 0) == (s != 0) == (count < 4)
        assert s == (v + b) % PRIME
        hist[types[k], bool(v), bool(b), bool(s)] += 1
        if n == 4:
            total, _, col = soft_sites.reduced(rows[k], list(range(4, 49, 4)))
            a = (total - col) / col
            assert ratio == a.numerator * pow(a.denominator, -1, PRIME) % PRIME
        else:
            controls.append(
                f"{k} {value} {edges[k]} " + " ".join(map(str, cycle)) + "\n"
            )
    assert sum(hist.values()) == len(rows)
    print(n, "loops: pieces | count | nonzero vertex, column, sum")
    totals = [0] * 3
    for (typ, *flags), cnt in sorted(hist.items(), reverse=True):
        cells = [int(v) * cnt for v in flags]
        print(typ, cnt, *cells)
        totals = [a + b for a, b in zip(totals, cells)]
    print("all", len(rows), *totals)
    print("witness sha256", sha256(raw.encode()).hexdigest())
    if n == 6:
        assert totals == [1310, 1972, 1972]
        worker_control(temp)
        direct = subprocess.run(
            [str(temp / "original")],
            input="".join(controls),
            text=True,
            capture_output=True,
            check=True,
        ).stdout
        assert len(direct.splitlines()) == len(rows)
        for j, line in enumerate(direct.splitlines()):
            k, x, y = map(int, line.split())
            assert j == k and x == y
        print(
            "19-edge controls",
            len(rows),
            "sites",
            18 * len(rows),
            "density evaluations",
            18 * 3 * 6 * len(rows),
        )
        print("control sha256", sha256(direct.encode()).hexdigest())
    else:
        assert totals == [19, 34, 34]


if __name__ == "__main__":
    assert all(PRIME % i for i in range(2, isqrt(PRIME) + 1))
    with tempfile.TemporaryDirectory() as name:
        directory = Path(name)
        compile_worker(HERE / "soft_support.cpp", directory / "gauge")
        run(directory, 4)
        run(directory, 6)
