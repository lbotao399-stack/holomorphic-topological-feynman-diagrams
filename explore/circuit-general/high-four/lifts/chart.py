"""Four-loop oriented graphs, direct integer densities and unlifted numerators."""

from pathlib import Path
import sys
from random import Random
from types import SimpleNamespace

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [
    str(ROOT / "code"),
    str(HERE.parent / "census"),
    str(ROOT / "explore/nonSP/verify/k4_periods"),
]
from htk.graph import Graph
from htk.treeflow import tree_flow
from enumerate_four import skeletons, record, census, require
import current_minor


def frame(d, sk, seed):
    s = len(skeletons()[sk][0])
    m = 4 * d - 2 - s
    rng = Random(seed)
    unit = [[int(i == j) for j in range(d)] for i in range(d)]
    if seed < 100:
        labels = list(range(d)) + [rng.randrange(d) for _ in range(m - d - 1)]
        if seed:
            rng.shuffle(labels)
        head = [unit[j] for j in labels]
    else:
        head = [[rng.randint(-4, 4) for i in range(d)] for _ in range(m - 1)]
    return [[0] * d for _ in range(s)] + head + [[-sum(col) for col in zip(*head)]]


def system(row, src):
    graph = Graph(len(src), row["edges"])
    C = [list(map(int, r)) for r in graph.cycle_matrix()]
    Y = [list(map(int, r)) for r in tree_flow(graph, src)]
    return SimpleNamespace(n=4, N=graph.ne, C=C), Y


def point(model, t):
    graph, Y = model
    c = fmpz_mat(graph.C)
    tx = fmpz_mat([[q * a for a in r] for q, r in zip(t, c.transpose().tolist(), strict=True)])
    m = c * tx
    u = m.det()
    a = (m.inv() * int(u)).numer_denom()
    require(a[1] == 1, "Adjugate")
    z = fmpz_mat(Y)
    y = (z * int(u) - c.transpose() * a[0] * tx.transpose() * z).transpose().tolist()
    matrix = [[a * b for a, b in zip(r[1:], v[1:])] for v in y for r in graph.C]
    num, rem = divmod(fmpz_mat(matrix).det(), t[0] * u ** (4 * len(y) - 4))
    require(not rem, "Integer numerator")
    return int(num)
