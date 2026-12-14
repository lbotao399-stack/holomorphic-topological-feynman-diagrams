"""Exact projective upper and lower bounds from the two signed cube polynomials."""

import json
import subprocess
import sys
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from hashlib import sha256
from math import prod, factorial, isqrt, lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx

here = Path(__file__).resolve().parent
sign = json.loads((here / "cube_sign.json").read_text())
edges = [
    (0, 5),
    (3, 6),
    (0, 7),
    (1, 4),
    (1, 6),
    (1, 7),
    (2, 4),
    (2, 5),
    (2, 7),
    (3, 4),
    (3, 5),
    (0, 6),
]


def rank(S):
    G = nx.Graph()
    G.add_nodes_from(range(8))
    G.add_edges_from(e for i, e in enumerate(edges) if not S >> i & 1)
    return S.bit_count() + 1 - nx.number_connected_components(G)


def log_lower(i):
    t = Q(15 - i, 15 + i)
    return 2 * sum(t**k / k for k in range(1, 201, 2))


def ceil(q):
    return -(-q.numerator // q.denominator)


def table():
    # Lower entropy bounds for each possible degree histogram.
    h = {a: Q(a, 2) * log_lower(a) for a in range(2, 14)}
    rows = {}
    for r in combinations_with_replacement(range(2, 13, 2), 11):
        odd = 75 - sum(r)
        if odd not in range(5, 14, 2):
            continue
        seq = (*r, odd)
        key = (odd << 24) + sum(1 << (2 * i - 4) for i in r)
        b = prod(Q(i, 15) ** i for i in seq)
        # The exponential prefactor exp(-sum alpha_i log(15/a_i))
        # is exactly the positive square root of b.
        root = isqrt((b.numerator << 200) // b.denominator) + 1
        H = sum(h[i] for i in seq)
        # Upper argument of the positive Taylor polynomial. The discarded
        # geometric tail of log fits within 2^-64 for each input.
        H = Q(ceil(H * (1 << 64)) + 1000, 1 << 64)
        s = sum(H**j / factorial(j) for j in range(12))
        assert key not in rows
        rows[key] = min(1 << 48, ceil(s * root / (1 << 52)))
    return rows


def intervals(exe, filename, i, rows, ranks):
    M = [[0, 10, 1], [2, 7, 8]][i]
    marks = [2 + 2 * (j in M) + (j == M[-1]) for j in range(12)]
    raw = [*marks, *ranks, len(rows), *(z for k, v in rows.items() for z in (k, v))]
    z = subprocess.check_output(
        [str(exe), str(filename)], input=" ".join(map(str, raw)).encode()
    )
    assert len(z.splitlines()) == 1848
    vals = [
        (a << 128) + (b << 64) + c
        for a, b, c in [map(int, k.split()) for k in z.splitlines()]
    ]
    q = Q(sum(vals[::2]), sign["denominator"] << 88)
    u = Q(sum(vals[1::2]), sign["denominator"] << 105)
    return dict(cuts=sha256(z).hexdigest(), hepp=str(q), upper=str(u))


def lower(exe, filename, i):
    M = [[0, 10, 1], [2, 7, 8]][i]
    marks = [2 + 2 * (j in M) + (j == M[-1]) for j in range(12)]
    # Five oriented faces of the cube, every edge in at most two.
    cycles = [[4, 1, 7, 2], [0, 6, 1, 7], [4, 3, 6, 1], [5, 0, 7, 2], [5, 3, 6, 0]]

    def row(c):
        active = set(zip(c, c[1:] + c[:1]))
        assert all((min(i, j), max(i, j)) in edges for i, j in active)
        return [int((i, j) in active) - int((j, i) in active) for i, j in edges]

    C = list(map(row, cycles))
    import sympy as sy
    from itertools import combinations

    minor = sy.Matrix(C)
    assert {minor[:, list(cols)].det() for cols in combinations(range(12), 5)} == {
        -1,
        0,
        1,
    }
    beta = []
    for a in range(2, 14):
        k = (a if a % 2 == 0 else 15 - a) // 2
        beta.append(
            Q(2**k * factorial(k - 1), prod(15 - 2 * j for j in range(1, k + 1)))
        )
    D = lcm(*(z.denominator for z in beta))
    assert D == 45045
    data = [
        *marks,
        *(x for r in C for x in r),
        *(int(z * D) for z in beta),
        pow(360360**5, -1, 2**61 - 1),
    ]
    out = subprocess.check_output(
        [str(exe), str(filename)], input=" ".join(map(str, data)).encode()
    )
    u, v, t, *counts = map(int, out.split())
    ref = sign["placements"][i]
    assert Q(u, sign["denominator"] * D**11) == Q(ref["mass"])
    assert Q(v, u * 15**11) == Q(ref["mean"])
    assert len(counts) == 12 and sum(counts) == ref["terms"]
    return dict(
        section_counts=counts, lower=str(Q(t, 10**48 * sign["denominator"] * D**11))
    )


def main(cache):
    r = list(map(rank, range(4096)))
    rows = table()
    out = []
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "cube"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-fopenmp",
                "-std=c++17",
                str(here / "cube_sector.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        mean = Path(temp) / "mean"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                str(here / "cube_mean.cpp"),
                "-lgmpxx",
                "-lgmp",
                "-o",
                str(mean),
            ],
            check=True,
        )
        for i in range(2):
            filename = cache / f"cube-sign-{i}.bin"
            assert (
                sha256(filename.read_bytes()).hexdigest()
                == sign["placements"][i]["digest"]
            )
            out.append(intervals(exe, filename, i, rows, r))
            out[-1].update(lower(mean, filename, i))
    assert sum(Q(t["upper"]) for t in out) < Q(241, 40)
    assert sum(Q(t["lower"]) for t in out) > Q(68654, 10**12)
    return dict(histograms=len(rows), placements=out)


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=2))
