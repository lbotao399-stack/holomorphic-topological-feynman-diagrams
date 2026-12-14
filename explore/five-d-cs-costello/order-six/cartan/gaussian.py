"""Full-covariance Gaussian lower bounds on complete marked periods."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys
import subprocess

import networkx as nx

here = Path(__file__).resolve().parent


def scale():
    def series(k, n):
        return sum(Q((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))

    pi = 16 * series(5, 16) - 4 * series(239, 5)
    e = sum(Q(1, factorial(j)) for j in range(20))
    return (4 * pi * e / 15) ** 11 * 2 ** (24 * 15 - 12 * 22) * 10**70 / 1596672000**2


def graph(cube):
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
        edges[6] = (2, 3)
        edges[11] = (4, 6)
    cotrees = [
        s
        for s in combinations(range(12), 5)
        if nx.is_tree(nx.Graph([e for j, e in enumerate(edges) if j not in s]))
    ]
    assert len(cotrees) == (384 if cube else 336)
    cycles = (
        [[4, 1, 6, 3], [0, 7, 1, 6], [4, 2, 7, 1], [5, 2, 7, 1, 6, 3], [5, 0, 6, 3]]
        if cube
        else [
            [2, 5, 3],
            [2, 7, 0, 5],
            [4, 1, 7, 0, 5, 3],
            [6, 1, 7, 0],
            [4, 6, 0, 5, 3],
        ]
    )
    C = []
    for c in cycles:
        E = set(zip(c, c[1:] + c[:1]))
        C.append([int(e in E) - int((e[1], e[0]) in E) for e in edges])
    return [len(cotrees)], [v for s in cotrees for v in s], [v for r in C for v in r]


def payload(ref):
    j = ref["placement"]
    cube = j < 200
    if cube:
        section = 1
        M = [0, 10, 11] if j == 97 else [2, 7, 8]
    else:
        section = ref["section"]
        M = ref["markers"]
    mark = [2 + 2 * (i in M) + (i == ref["distinguished"]) for i in range(12)]
    assert sum(mark) == 31
    n, bases, C = graph(cube)
    ratio = scale()
    return " ".join(
        map(str, [*n, section, *bases, *C, *mark, ratio.numerator, ratio.denominator])
    ).encode()


def build(target):
    subprocess.run(
        [
            "g++",
            "-O3",
            "-ffp-contract=off",
            "-march=native",
            "-std=c++17",
            "-fopenmp",
            str(here / "gaussian.cpp"),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(target),
        ],
        check=True,
    )


def run(exe, ref, source):
    assert sha256(source.read_bytes()).hexdigest() == ref["digest"]
    output = subprocess.check_output([str(exe), str(source)], input=payload(ref))
    count, missed, floor = map(int, output.split())
    assert count == ref["terms"] and floor > 0
    return dict(j=ref["placement"], terms=count, omitted=missed, lower35=floor)


def main(triangle, cube):
    out = {}
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "gaussian"
        build(exe)
        for name in ("triangle", "cube"):
            raw = json.loads((here / (name + "_sign.json")).read_text())
            data = []
            for index, ref in enumerate(raw["placements"]):
                path = (
                    triangle / str(ref["placement"]) / "full-0.bin"
                    if name == "triangle"
                    else cube / f"cube-sign-{index}.bin"
                )
                item = run(exe, ref, path)
                print(item, file=sys.stderr, flush=True)
                data.append(item)
            out[name] = data
    return out


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
