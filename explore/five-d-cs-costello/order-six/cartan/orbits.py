"""Rank of all six Cartan rows after exact integration of marks and averaging length labels."""

from argparse import ArgumentParser
from collections import defaultdict
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mat, nmod_mat
import networkx as nx
import shift
import soft

HERE = Path(__file__).resolve().parent
CHECK = HERE.parents[3] / "notes/reviews/2026-12-13-cartan-core.py"
helper = runpy.run_path(str(CHECK))
P = helper["p"]
TESTS = (0, 3, 5, 2, 4, 6)


def groups():
    """Restore all test columns before the final shifts. Include the dropped graph."""
    V, raw, points, _ = shift.residual(shift.polynomial_tables())
    cores = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    graph = defaultdict(list)
    for (j, g, m, d, _), line in zip(raw, points, strict=True):
        _, edges = soft.census.expanded_graph(cores[g], [1 + i for i in m], 10)
        cut = list(soft.critical(edges))
        if cut and cut[0][0] in (1, 5):
            continue
        tag, *terms = map(int, line.split())
        rows = [terms[k : k + 36] for k in range(144, len(terms), 36)]
        assert len(rows) == 7 and tag == j and d % shift.SCALE == 0
        graph[g].append(
            [
                j,
                m,
                d // shift.SCALE,
                [rows[a] for a in TESTS],
                [[v[a] for a in TESTS] for v in V[j]],
            ]
        )
    assert len(graph) == 14 and sum(len(rows) for rows in graph.values()) == 599
    return graph


def evaluator(temp):
    # Keep the signed exterior product and integration rule of the core audit.
    # Give it six rows instead of three, and a list of arbitrary resistance settings.
    src = CHECK.with_suffix(".cpp").read_text()
    a = src.index("    for (int n = 1; n <= 3; n++)")
    b = src.index("      invert();", a)
    src = src[:a] + """    int count; cin >> count;
    for(int n=0;n<count;++n) {
      for(auto &x:T) cin >> x;
""" + src[b:]
    for old, new, n in (
        ("w[3][18]", "w[6][18]", 1),
        ("active[3]", "active[6]", 1),
        ("out[3]", "out[6]", 1),
        ("d < 3;", "d < 6;", 2),
    ):
        assert src.count(old) == n
        src = src.replace(old, new)
    file = temp / "evaluate.cpp"
    exe = temp / "evaluate"
    file.write_text(src)
    subprocess.run(["c++", "-O3", "-std=c++17", str(file), "-o", str(exe)], check=True)
    return exe


def setup(E, g, rows):
    C, paths = helper["frame"](E)
    ordered = []
    for j, m, D, W, _ in rows:
        assert 0 < D < P and max(abs(t) for v in W for t in v) < P
        marks = [i for i, h in enumerate(m) if h]
        assert sum(m) == len(marks) == 3
        full = []
        for i, (a, b) in enumerate(E):
            if m[i]:
                l = 10 + marks.index(i)
                full.extend([(a, l), (l, b)])
            else:
                full.append((a, b))
        mat = [[int(a == i) - int(b == i) for a, b in full] for i in range(12)]
        ext = [[x for x, n in zip(row, m) for _ in range(1 + n)] for row in C]
        sign = int(fmpz_mat(mat + ext).det())
        assert sign
        signed = [r[:] for r in C]
        if sign < 0:
            signed[-1] = [-z for z in signed[-1]]
        routes = [paths[v] for e in marks for v in E[e]]
        ordered.append(
            " ".join(map(str, [g, j, D, *marks] + sum(signed + routes + W, [])))
        )
    return ordered


def orbit(aut, seed):
    base = [
        1 + (37 * seed + 521 * k + 41 * k * k) * (13 * seed + 1283 * k + 1) % 10007
        for k in range(15)
    ]
    if len(aut) > 16:
        subgroup = [f for f in aut if f[seed] == seed]
        base = [base[min(f[i] for f in subgroup)] for i in range(15)]
    return sorted({tuple(base[i] for i in f) for f in aut})


def scan(g, rows, E, exe):
    G = nx.Graph(map(tuple, E))
    aut = sorted(
        tuple(E.index(sorted([f[a], f[b]])) for a, b in E)
        for f in nx.algorithms.isomorphism.GraphMatcher(G, G).isomorphisms_iter()
    )
    assert len(set(aut)) == len(aut)
    planar = nx.check_planarity(G)[0]
    assert (g == 65) == nx.is_isomorphic(G, nx.petersen_graph())
    V = [t for r in rows for t in r[-1]]
    if not planar:
        assert all(t[2] == t[5] == 0 for t in V)
    if g == 65:
        assert all(5 * t[0] + 6 * t[1] == 0 for t in V)
    upper = fmpz_mat(V).rank()
    known = fmpz_mat([v[:3] for v in V]).rank()
    assert (upper, known) == ((6, 3) if planar else (3, 1) if g == 65 else (4, 2))
    ordered = setup(E, g, rows)
    matrix = []
    sizes = []
    for seed in range(1, upper + 1):
        settings = orbit(aut, seed)
        data = " ".join(map(str, helper["nodes"] + helper["weights"])) + "\n"
        batch = (
            " "
            + str(len(settings))
            + " "
            + " ".join(map(str, sum(settings, ())))
            + "\n"
        )
        data += "".join(e + batch for e in ordered)
        out = subprocess.check_output([str(exe)], input=data.encode())
        Z = [0] * 6
        for line, row in zip(out.splitlines(), rows, strict=True):
            gid, tag, *vals = map(int, line.split())
            assert (gid, tag) == (g, row[0]) and len(vals) == 6 * len(settings)
            for j, x in enumerate(vals):
                Z[j % 6] = (Z[j % 6] + x) % P
        matrix.append(Z)
        sizes.append(len(settings))
    rank = nmod_mat(matrix, P).rank()
    assert rank == upper and nmod_mat([row[:3] for row in matrix], P).rank() == known
    pivot = (
        ([0] if g == 65 else [0, 1])
        + ([2] if planar else [])
        + [3, 4]
        + ([5] if planar else [])
    )
    det = int(nmod_mat([[row[j] for j in pivot] for row in matrix], P).det())
    assert det
    print(g, len(rows), len(aut), rank, known, det, file=sys.stderr, flush=True)
    return dict(
        graphs=len(rows),
        aut=len(aut),
        planar=planar,
        sizes=sizes,
        matrix=matrix,
        columns=pivot,
        det=det,
        rank=rank,
        known=known,
    )


def run(indices):
    helper["moments"](json.loads((HERE / "core.json").read_text()))
    cores = json.loads((HERE.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    graph = groups()
    out = {}
    with TemporaryDirectory() as temp:
        exe = evaluator(Path(temp))
        for g in sorted(indices or graph):
            out[g] = scan(g, graph[g], cores[g]["edges"], exe)
    return dict(
        modulus=P,
        tests=TESTS,
        rows=out,
        rank=sum(v["rank"] for v in out.values()),
        known=sum(v["known"] for v in out.values()),
        evaluations=sum(v["graphs"] * sum(v["sizes"]) for v in out.values()),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("cores", nargs="*", type=int)
    print(json.dumps(run(parser.parse_args().cores), indent=2))
