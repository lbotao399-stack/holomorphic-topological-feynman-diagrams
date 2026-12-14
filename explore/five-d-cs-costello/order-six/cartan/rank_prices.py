"""Integer enclosures for full marked periods on the two planar five-loop cores."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys
import subprocess

import networkx as nx
import gaussian
import star_bl

here = Path(__file__).resolve().parent
denominator = 14370048000
dyadic = 1 << 112
directions = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def normalization():
    def series(k, n):
        return sum(Q((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))

    pi = 16 * series(5, 16) - 4 * series(239, 5)
    x = Q(17, 15) ** 187
    factor = Q(isqrt((x.numerator << 256) // x.denominator), 1 << 128)
    assert factor**2 < x
    return dyadic**2 * (4 * pi / 15) ** 11 * factor * 2 ** (24 * 15 - 12 * 22)


def dual(cube):
    n, tr, C = gaussian.graph(cube)
    edges = ("02 01 12 34 14 13 35 25 23 %s 05 04" % ("45" if cube else "03")).split()
    F = [tuple(map(int, e)) for e in edges]
    trees = [
        s for s in combinations(range(12), 5) if nx.is_tree(nx.Graph([F[j] for j in s]))
    ]
    assert tr == [v for t in trees for v in t]
    return n, tr, C, F


def build(base, cube, probes):
    n, tr, C, F = dual(cube)
    ratio = normalization()
    payload = [
        *n,
        *tr,
        *C,
        *[u for e in F for u in e],
        ratio.numerator,
        ratio.denominator,
    ]
    (base / "data").write_text(" ".join(map(str, payload)))
    (base / "data.probes").write_text("".join("%d %d %d\n" % tuple(r) for r in probes))
    star_bl.tables(base / "table")
    preamble, sep, _ = (here / "gaussian.cpp").read_text().partition("\nint main(")
    assert sep and "bool verify(" in preamble
    (base / "price.cpp").write_text(
        preamble + "\n" + (here / "rank_prices.cpp").read_text()
    )
    subprocess.run(
        [
            "g++",
            "-O3",
            "-ffp-contract=off",
            "-march=native",
            "-std=c++17",
            "-DMESH_AFFINITY",
            "-DMESH_GEOMETRIC",
            "-I",
            here,
            base / "price.cpp",
            "-lgmpxx",
            "-lgmp",
            "-o",
            base / "price",
        ],
        check=True,
    )
    return F


def run(base, path, d, stride=1, mode=2):
    proc = [
        base / "price",
        base / "data",
        base / "table",
        str(d),
        str(stride),
        str(mode),
    ]
    digest = sha256()
    with subprocess.Popen(
        ["zstd", "-dc", path], stdout=subprocess.PIPE
    ) as i, subprocess.Popen(proc, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as f:
        while block := i.stdout.read(32 * 65536):
            f.stdin.write(block)
            digest.update(block)
        assert i.wait() == 0
        f.stdin.close()
        rows = [list(map(int, s.split())) for s in f.stdout]
        assert f.wait() == 0
    n, used, lost = rows.pop(0)
    assert stride != 1 or used == n
    return dict(rows=n, used=used, missed=lost, sha256=digest.hexdigest(), prices=rows)


def meta(cube, d):
    stem = "cube_rank" if cube else "triangle_merge"
    info = json.loads((here / (stem + ".json")).read_text())
    if not cube:
        info = info[str(d)]
    assert info["denominator"] == denominator
    return info["merged"]


def totals(runs):
    result = []
    for cols in zip(*(r["prices"] for r in runs), strict=True):
        a, b, c, d = map(sum, zip(*cols, strict=True))
        result.append([a - d, c - b])
    return result


def verify(rec, cube, d, probes):
    ref = meta(cube, d)
    assert rec["rows"] == rec["used"] == ref["rows"]
    assert rec["sha256"] == ref["sha256"]
    assert len(rec["prices"]) == len(probes)
    for a, b, c, d in rec["prices"]:
        assert 0 <= a <= c and 0 <= b <= d


def certified(out, probes):
    return dict(
        denominator=denominator * dyadic,
        directions=probes,
        intervals=totals(out),
        streams=out,
    )


cube_probes = (
    directions
    + [(1, j, j * j) for j in (1, 4, 9, 16, 22, 23, 24, 25, 26, 27, 30, 36, 49, 64)]
    + [(0, 1, 50)]
)


def compact(numerators, scale):
    lower, upper = numerators
    return [
        scale * lower // (denominator * dyadic),
        -(-scale * upper // (denominator * dyadic)),
    ]


def cube_result(rec):
    verify(rec, True, 11, cube_probes)
    out = certified([rec], cube_probes)
    out["search"] = 3
    out["bounds12"] = [compact(v, 10**12) for v in out["intervals"]]
    return out


def cube_main(path):
    with TemporaryDirectory() as temp:
        base = Path(temp)
        build(base, True, cube_probes)
        rec = run(base, path, 11, mode=3)
        return cube_result(rec)


if __name__ == "__main__":
    print(json.dumps(cube_main(Path(sys.argv[1])), indent=2))
