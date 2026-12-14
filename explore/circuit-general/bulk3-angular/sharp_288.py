"""Binary forms certifying direction ranks on original cube 288 and with 286."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json
from flint import fmpq, fmpq_mat
import networkx as nx

from direct_rank import COLUMNS, row
from sharp_286 import load, rank

HERE = Path(__file__).resolve().parent
CHORDS = (5, 7, 11, 14, 15)


def lin(*terms):
    return [sum(c * v[j] for c, v in terms) for j in range(5)]


def response(edge, s, x, y):
    return lin((s + x, edge[0]), (y - s, edge[1]), (s - x, edge[2]))


def chord_test(K, F):
    T = sum(F, [])
    A = lin((1, T[21]), (-1, T[22]), (1, T[23]))
    B = lin((1, T[45]), (-1, T[46]))
    C = (lin((1, T[21]), (-1, T[23])), T[22])
    D = (lin((1, T[34]), (-2, T[35])), T[34])
    E = (T[45], T[46])
    for s, x, y in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        c, d, e = [lin((x, X), (y, Y)) for X, Y in (C, D, E)]
        assert [response(F[j], s, x, y) for j in CHORDS] == [
            lin((1, c), (-s, A)),
            lin((1, c), (s, A)),
            d,
            lin((s, B), (-1, e), (Q(3 * (s + x), 8), K)),
            lin((s, B), (1, e), (Q(3 * (s - x), 8), K)),
        ]
    return A, B, C, D, E


def determinant(rows):
    return Q(
        str(
            fmpq_mat(
                [[fmpq(x.numerator, x.denominator) for x in r] for r in rows]
            ).det()
        )
    )


def forms(fixed, pencils, size):
    """Certify full homogeneous degree-size span by multilinear determinants."""
    degree = size
    width = len(fixed) + size
    assert width <= 5
    choices = []
    matrix = []
    for columns in combinations(range(5), width):
        for selected in combinations(range(len(pencils)), size):
            form = [Q(0)] * (degree + 1)
            for t in product((0, 1), repeat=degree):
                rows = fixed + [pencils[i][a] for i, a in zip(selected, t, strict=True)]
                form[sum(t)] += determinant([[r[j] for j in columns] for r in rows])
            if len(rank(matrix + [form])) == len(matrix):
                continue
            matrix.append(form)
            choices.append(
                dict(
                    columns=list(columns),
                    pencils=list(selected),
                    coefficients=list(map(str, form)),
                )
            )
            if len(matrix) == degree + 1:
                d = determinant(matrix)
                assert d
                return dict(degree=degree, forms=choices, determinant=str(d))
    raise AssertionError((degree, len(matrix)))


def check(data):
    bare = json.loads((HERE / "bare_288.json").read_text())
    assert data["index"] == 288 and data["bare"] == bare["bare_coefficient"]
    edges = bare["original"]["edges"]
    assert nx.is_tree(nx.Graph(e for i, e in enumerate(edges) if i not in CHORDS))
    K = row(data["bare"])
    F = [[row(z) for z in u] for u in data["currents"]]
    assert len(F) == 16 and all(len(e) == 3 for e in F)
    for v in range(12):
        for k in range(3):
            assert lin(
                *[
                    (int(v == i) - int(v == j), F[t][k])
                    for t, (i, j) in enumerate(edges)
                ]
            ) == lin((int(v == 8 + k) - int(v == 11), K))
    A, B, C, D, E = chord_test(K, F)
    P = [C, D, E]
    anti = forms([K], P, 3)
    mixed = forms([K, A, B], P, 2)
    full = [K] + [v for pair in P for v in pair]
    selected = rank(full)
    assert len(selected) == 5
    L, G = load(286)
    both = forms(
        [K, L],
        P + [(response(G[j], 0, 1, 0), response(G[j], 0, 0, 1)) for j in CHORDS],
        3,
    )
    T = determinant([K, A, B, L, response(G[15], 1, 0, 0)])
    assert T
    return dict(
        columns=COLUMNS,
        chords=list(CHORDS),
        antisymmetric=anti,
        mixed=mixed,
        antisymmetric_plane=dict(
            rows=selected, determinant=str(determinant([full[i] for i in selected]))
        ),
        both_cubes_antisymmetric=both,
        both_cubes_symmetric=str(T),
    )


if __name__ == "__main__":
    print(
        json.dumps(check(json.loads((HERE / "current_288.json").read_text())), indent=1)
    )
