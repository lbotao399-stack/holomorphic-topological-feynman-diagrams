"""Rational cubature over every placement on the 14 remaining six-loop cores."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flint import fmpq_mat, nmod_mat
import soft

HERE = Path(__file__).resolve().parent
P = 1000000007


def nodes():
    indices = [a for a in product(range(4), repeat=3) if sum(a) <= 4]
    matrix = fmpq_mat([[prod(x ** (2 * power) for x, power in zip(a, k))
                       for a in indices] for k in indices])
    rhs = fmpq_mat([[str(prod(F(4 ** (2 * n), 2 * n + 1) for n in k))]
                    for k in indices])
    weights = matrix.solve(rhs)
    grid = []
    for j, a in enumerate(indices):
        values = list(product(*[(x, -x) if x else (0,) for x in a]))
        weight = F(str(weights[j, 0])) / len(values)
        for v in values:
            grid.append(tuple(F(x + 4, 8) for x in v) + (weight,))
    tests = [k for k in product(range(7), repeat=3) if sum(k) <= 9]
    for k in tests:
        assert sum(p[3] * prod(x ** n for x, n in zip(p, k)) for p in grid) == prod(
            F(1, n + 1) for n in k
        )
    return grid, len(tests)


def compile_run(data):
    source = (HERE.parent / "color-spans" / "values.cpp").read_text().split("int main()")[0]
    assert source.count("F density(") == source.count("F factor=scale;") == 1
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;", "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;"
    )
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        (folder / "core.cpp").write_text(source + (HERE / "core_main.cpp").read_text())
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-o", str(folder / "core"), str(folder / "core.cpp")],
            check=True,
        )
        return subprocess.run(
            [str(folder / "core")], input=data, text=True, capture_output=True, check=True
        ).stdout


def run(path):
    stream = Path(path).read_bytes()
    assert sha256(stream).hexdigest() == json.loads((HERE / "star.json").read_bytes())["outputs_sha256"]
    core = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    grid, tests = nodes()
    data = [str(len(grid))]
    for p in grid:
        data.append(" ".join(str(x.numerator * pow(x.denominator, -1, P) % P) for x in p))
    graph = {}
    leading = set()
    for line in stream.splitlines():
        r = json.loads(line)
        if isinstance(r, dict):
            continue
        j, g, m, D, W = r
        assert sum(m) == 3 and set(m) == {0, 1}
        assert 0 < D < P and all(len(w) == 36 and max(map(abs, w)) < P for w in W)
        _, edges = soft.census.expanded_graph(core[g], [1 + k for k in m], 10)
        _, C, f = soft.frame(edges)
        row = [g, j, D] + m + sum(C + f + W, [])
        data.append(" ".join(map(str, row)))
        graph[j] = g
        if any(W[2]):
            leading.add(g)
    assert len(graph) == 598
    out = compile_run("\n".join(data) + "\n")
    accum = defaultdict(lambda: [0] * 9)
    for line in out.splitlines():
        g, j, *a = map(int, line.split())
        assert graph.pop(j) == g and len(a) == 9
        accum[g] = [(x + y) % P for x, y in zip(accum[g], a)]
    assert not graph and len(accum) == 14
    result = {}
    for g, z in sorted(accum.items()):
        values = [z[k : k + 3] for k in range(0, 9, 3)]
        rank = nmod_mat(values, P).rank()
        assert rank == 2 + int(g in leading)
        result[g] = dict(rank=rank, values=values)
    return dict(
        cubature=[[str(x) for x in p] for p in grid if all(x >= F(1, 2) for x in p[:3])],
        nodes=len(grid), tests=tests, modulus=P, evaluations_sha256=sha256(out.encode()).hexdigest(),
        ranks=result, total=sum(x["rank"] for x in result.values()),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    print(json.dumps(run(parser.parse_args().path), indent=2))
