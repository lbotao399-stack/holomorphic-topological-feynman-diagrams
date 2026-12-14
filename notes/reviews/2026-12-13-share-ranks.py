"""Audit four-share lower bounds by differentiating the grounded potential."""

from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from math import prod
import json, subprocess, sys
import networkx as nx
from flint import fmpq as Q, fmpq_mat as Matrix
import verify_20261213_bulk3_angular as base

sys.path.insert(0, str(base.BULK))
import share_rank

check = base.check


def compress(row):
    edges = list(map(tuple, row["edges"]))
    graph = nx.Graph(edges)
    chains = []
    for u in range(8):
        for w in graph[u]:
            path = [u, w]
            while path[-1] >= 8:
                (v,) = set(graph[path[-1]]) - {path[-2]}
                path.append(v)
            if path[-1] > u:
                chains.append(tuple(path))
    chains.sort(reverse=True)
    core = [(p[0], p[-1]) for p in chains]
    marks = [next(i for i, p in enumerate(chains) if u in p) for u in range(8, 12)]
    pieces = [[edges.index(tuple(sorted(e))) for e in zip(p, p[1:])] for p in chains]
    check(sorted(sum(pieces, [])) == list(range(16)), "Partition")
    tree = nx.Graph()
    tree.add_nodes_from(range(8))
    chords = []
    for i, (u, v) in enumerate(core):
        if nx.has_path(tree, u, v):
            chords.append(i)
        else:
            tree.add_edge(u, v)
    check(len(chords) == 5, "Cycles")
    return chains, core, marks, pieces, chords


def coordinates(data, t):
    chains, core, marks, pieces, chords = data
    lengths = [sum(t[i] for i in path) for path in pieces]
    shares = []
    for j, e in enumerate(marks):
        r = chains[e].index(j + 8)
        shares.append(sum(t[i] for i in pieces[e][:r]) / lengths[e])
    jac = prod(prod(t[i] / lengths[e] for i in p) for e, p in enumerate(pieces))
    return lengths, shares, jac


def grounded(data, lengths, shares):
    chains, core, marks, pieces, chords = data
    inc = base.incidence(core, list(range(8)))
    A = Matrix(inc)
    B = Matrix([[x / r for x in row] for r, row in zip(lengths, inc)])
    Z = B * (A.transpose() * B).inv()
    response = (
        Matrix([[int(i == j) for j in range(12)] for i in range(12)])
        - Z * A.transpose()
    )
    current = []
    for j, e in enumerate(marks):
        a, b = core[e]
        q = Matrix([[Q(int(v == a)) - shares[j] * inc[e][v]] for v in range(7)])
        current.append(Z * q)
    jac = []
    for c in chords:
        for j in range(3):
            row = [
                response[c, e] * (int(i == j) - int(i == 3))
                for i, e in enumerate(marks)
            ]
            row.extend(
                -response[c, e] * (current[j][e, 0] - current[3][e, 0])
                for e in range(1, 12)
            )
            jac.append(row)
    return Matrix(jac).det()


def check_basis(row, chains):
    # Independently validate the integer input read by the production C++ program.
    C = share_rank.graph_data(row)
    check(len(C) == 17 and all(len(r) == 12 for r in C[:13]), "Input dimensions")
    seq = sorted(chains, key=lambda p: (p[0], p[1]))
    core = [(p[0], p[-1]) for p in seq]
    incidence = Matrix(base.incidence(core, list(range(8))))
    check(
        Matrix(C[:5]).rank() == 5 and Matrix(C[:5]) * incidence == Matrix(5, 7),
        "Cycle test",
    )
    check(
        Matrix(C[5:13]) * incidence
        == Matrix([[int(i == j) for j in range(7)] for i in range(8)]),
        "Flow test",
    )
    for j, (e, a, b) in enumerate(C[13:]):
        check(core[e] == (a, b) and 8 + j in seq[e], "Pin assignment")
    check(all(abs(x) <= 1 for z in C[:13] for x in z), "Bounded input")


def point_tests():
    signatures = []
    count = 0
    for row in base.DATA:
        i = row["index"]
        data = compress(row)
        check_basis(row, data[0])
        solve = base.original(i)
        sign = None
        for j in range(3):
            t = [Q(2 + (k + 3 * j + 1) ** (j + 2) + (k + 5) ** 2) for k in range(16)]
            lengths, shares, jac = coordinates(data, t)
            value = grounded(data, lengths, shares)
            original = solve(t)[0]
            check(abs(value * jac) == abs(original), ("Log determinant", i, j))
            if original:
                sig = int(value * jac / original)
                if sign is None:
                    sign = sig
                check(sign == sig, "Varying orientation")
            count += 1
        check(sign, ("No orientation", i))
        signatures.append(sign)
    return dict(
        graphs=len(signatures), evaluations=count, signs_sha256=base.digest(signatures)
    )


def rank_tests():
    from share_space import evaluate

    lines = []
    for row in base.DATA:
        _, core, marks, _, chords = compress(row)
        size = evaluate(row)[-1] + 2
        record = [
            row["index"],
            size,
            *sum((list(e) for e in core), []),
            *marks,
            *chords,
        ]
        lines.append(" ".join(map(str, record)))
    with TemporaryDirectory() as d:
        exe = Path(d) / "check"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        data = subprocess.check_output(
            [str(exe)], input="\n".join(lines) + "\n", text=True
        )
    values = [tuple(map(int, l.split())) for l in data.splitlines()]
    check([i for i, n, r in values] == list(range(410)), "Output")
    ranks = [r for i, n, r in values]
    return dict(
        prime=65521,
        evaluations=sum(n * n for i, n, r in values),
        computed=ranks,
        total=sum(ranks),
        histogram=Counter(ranks),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(rational=point_tests(), modular=rank_tests()), indent=2, sort_keys=True
        )
    )
