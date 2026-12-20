"""Three-loop residue, on the three probes that determine the sl2 counterterm."""

import json
import subprocess
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz_mat

from project import HERE, ROOT, chains, grouped, rows, sign, tetrahedron, waves

sys.path.insert(0, str(ROOT / "explore/circuit-general/tetrahedral-residue"))
sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
from current_minor import numerator
from htk.treeflow import tree_flow
from tetrahedron import weights

SCALE = F(6, factorial(7) * factorial(13))
CASES = (0, 1, -1)


def plan(g):
    c = g.cycle_matrix()
    paths = chains(g)
    assert [(t.vertices[0], t.vertices[-1]) for t in paths] == list(
        combinations(range(4), 2)
    )
    vectors = [[r[t.edges[0]] * t.signs[0] for r in c] for t in paths]
    choices = []
    for dimension in (3, 3, 2):
        block = []
        for subset in combinations(range(6), dimension):
            d = int(fmpz_mat([vectors[e][:dimension] for e in subset]).det())
            if d:
                block.append((subset, d))
        choices.append(block)
    for (a, x), (b, y), (d, z) in product(*choices):
        pattern = [int(k in a) + 2 * int(k in b) + 4 * int(k in d) for k in range(6)]
        if 7 in pattern:
            continue
        exp = tuple(
            t.length - 1 + m.bit_count() for t, m in zip(paths, pattern, strict=True)
        )
        value = weights(8).get(exp, 0)
        if value:
            yield (*pattern, sign(a + b + d) * x * y * z * value)


def inputs(g, tests):
    specs = list(plan(g))
    yield [len(specs), len(tests)]
    flow = tree_flow(
        g, [[0] * 10] * 4 + [[int(i == j) for j in range(10)] for i in range(9)]
    )
    lookup = {}
    for k, ch in enumerate(chains(g)):
        for i, e in enumerate(ch.edges):
            lookup[e] = (k, ch.signs[i])
    for e, c in enumerate(zip(*g.cycle_matrix(), strict=True)):
        yield [*lookup[e], *c, *map(int, flow[e])]
    yield from specs
    for row in tests:
        yield [x for p in row for x in p]


def direct(g, row):
    """Original eight by eight polynomial and uncollected monomials."""
    from types import SimpleNamespace

    source = [[0] * 5] * 4 + list(row)
    flow = [list(map(int, t)) for t in tree_flow(g, source)]
    data = SimpleNamespace(n=3, N=16, C=g.cycle_matrix())
    poly = numerator(data, source, flow)
    paths = chains(g)
    value = 0
    for exponent, coefficient in poly.terms():
        powers = tuple(map(int, exponent))
        group = tuple(t.length - 1 + sum(powers[e] for e in t.edges) for t in paths)
        m = weights(8).get(group, 0)
        for k in powers:
            m *= factorial(k)
        value += int(coefficient) * m
    return value


def calc(exe, g, extra=2):
    tests = []
    info = []
    for case in CASES:
        outputs, aut, table = grouped(g, case)
        assert outputs == tuple(range(4, 14))
        _colors, momenta = waves(case)
        for assignment, weight in table.items():
            tests.append([momenta[assignment.index(i)] for i in range(10)])
            info.append((case, weight))
    payload = "".join(" ".join(map(str, line)) + "\n" for line in inputs(g, tests))
    data = subprocess.check_output([exe], input=payload, text=True)
    values = list(map(int, data.split()))
    total = dict.fromkeys(CASES, 0)
    cnt = dict.fromkeys(CASES, 0)
    nonzero = dict.fromkeys(CASES, 0)
    checked = dict.fromkeys(CASES, 0)
    for row, (case, factor), v in zip(tests, info, values, strict=True):
        total[case] += factor * v
        cnt[case] += 1
        if v:
            nonzero[case] += 1
        if checked[case] < extra and (v or not checked[case]):
            assert direct(g, row) == v
            checked[case] += 1
    return {
        "counts": list(cnt.values()),
        "nonzero": list(nonzero.values()),
        "direct": sum(checked.values()),
        "value": [str(t * SCALE / aut) for t in total.values()],
    }


def build(directory):
    exe = Path(directory) / "residue"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-ftrapv",
            HERE / "residue.cpp",
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


def main():
    ref = json.loads((HERE.parent / "curvature.json").read_text())["graphs"]
    result = []
    with TemporaryDirectory() as d:
        exe = build(d)
        for i, g in rows():
            if not tetrahedron(g):
                assert ref[i]["value"][1] == "0"
                continue
            row = calc(exe, g)
            print(i, *row["value"], flush=True)
            assert row["value"][0] == ref[i]["value"][1]
            result.append(dict(index=i, **row))
    assert len(result) == 56
    total = [str(sum(F(row["value"][j]) for row in result)) for j in range(3)]
    text = json.dumps({"graphs": result, "total": total}, indent=2) + "\n"
    path = HERE / "residue.json"
    if "--write" in sys.argv:
        path.write_text(text)
    else:
        assert path.read_text() == text
    print("total", *total)


if __name__ == "__main__":
    main()
