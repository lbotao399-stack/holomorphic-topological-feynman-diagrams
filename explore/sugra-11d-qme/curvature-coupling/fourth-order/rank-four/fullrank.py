"""An eight-plus-four rank-five projection, with the scaling of fullrank.md."""

import json
import subprocess
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "third-order/constant-forms"
UNIT = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
LOW = ((1, 0), (0, 1), (1, 1), (1, -1))
HIGH = ((1, 0, 0), (0, 1, 0), (1, 2, 1), (-2, -3, -1))
TEST = LOW + tuple((-x, -y) for x, y in LOW)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def area(x, y):
    return x[0] * y[1] - x[1] * y[0]


def match(S):
    if not S:
        return 1
    return sum(
        area(S[0], S[j]) ** 2 * match(S[1:j] + S[j + 1 :]) for j in range(1, len(S))
    )


def waves():
    low = [(x, y, 0, 0, 0) for x, y in TEST]
    high = [(0, 0, x, y, z) for x, y, z in HIGH]
    W = [(p, (p[1], -p[0], 0, 0, 0)) for p in low[:4]]
    W += [(p, (0, 0, p[3], -p[2], 0)) for p in high[:3]]
    W += [(p, UNIT[4]) for p in low[4:] + high[3:]]
    assert not any(dot(p, v) for p, v in W[:7])
    assert not any(map(sum, zip(*(p for p, v in W))))
    assert fmpz_mat([p for p, v in W]).rank() == 5
    return W


def side(A, W):
    P = [W[i][0] for i in A]
    H = [p[2:] for p in P if any(p[2:])]
    assert len(H) == 2
    p, q = H
    d = area(p, q)
    assert d
    w = (
        0,
        0,
        Fraction(p[2] * q[1] - q[2] * p[1], d),
        Fraction(p[0] * q[2] - p[2] * q[0], d),
    )
    assert all(dot(w, u) == u[4] for u in P)
    g = len(P) // 2 - 1
    a = Fraction(6**g * factorial(g) ** 2, factorial(2 * g + 1))
    return a * d ** (2 * g) * Fraction(
        match(tuple(p[:2] for p in P if not any(p[2:]))), factorial(g)
    ), w


def splits(g, W):
    for I in combinations(range(7), 4):
        for J in combinations(range(7, 12), 2 * g - 2):
            A = I + J
            if sum(any(W[i][0][2:]) for i in A) != 2:
                continue
            B = tuple(i for i in range(12) if i not in A)
            yield A, B, (-1) ** sum(I)


def scalar_sewing(g, W):
    result = 0
    for A, B, sign in splits(g, W):
        x, u = side(A, W)
        y, v = side(B, W)
        left = [W[i][1][:4] for i in A if i < 7]
        right = [W[i][1][:4] for i in B if i < 7]
        alpha = int(fmpz_mat(left).det())
        beta = [int(fmpz_mat([axis[:4]] + right).det()) for axis in UNIT[:4]]
        result += sign * alpha * (dot(beta, v) - dot(beta, u)) * x * y
    return result


def direct_half_bracket(folder, W):
    # Evaluate the original three-form columns without projecting the internal wave.
    text = (SOURCE / "planar-nine/evaluate.cpp").read_text()
    text = text.replace("../symbols.cpp", str(SOURCE / "symbols.cpp"))
    text = text.replace("run<0>();run<2>();", "run<4>();")
    src = folder / "evaluate.cpp"
    src.write_text(text)
    exe = folder / "evaluate"
    subprocess.run(
        ["clang++", "-std=c++17", "-O3", "-ftrapv", src, "-o", exe], check=True
    )
    data = json.loads((SOURCE / "ward.json").read_text())
    table = next(s for s in data["positive_current_primitive"] if s["forms"] == 3)
    book = {}
    assignments = []
    for A, B, sign in splits(2, W):
        p = tuple(map(sum, zip(*(W[i][0] for i in A))))
        m = tuple(-x for x in p)
        left = [tuple(W[i] for i in A) + ((m, v),) for v in UNIT]
        right = [((p, v),) + tuple(W[i] for i in B) for v in UNIT]
        for word in left + right:
            book.setdefault(word, None)
        assignments.append((sign, p, left, right, A, B))
    cols = data["rank_certificates"][4]["basis"]
    lines = [" ".join(map(str, [len(cols), *cols, len(book)]))]
    lines.extend(" ".join(str(z) for p in word for u in p for z in u) for word in book)
    raw = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    rows = raw.splitlines()
    assert len(rows) == len(book) == 1560
    for row, w in zip(rows, book):
        values = list(map(int, row.split()))
        assert len(values) == len(table["numerators"])
        # ward.md has K = -P at unit coupling and canonical sign.
        book[w] = -Fraction(dot(table["numerators"], values), table["denominator"])
    total = 0
    for sign, p, left, right, A, B in assignments:
        current = [book[x] for x in left]
        assert not dot(current, p)
        x, u = side(A, W)
        y, v = side(B, W)
        det = int(fmpz_mat([W[i][1][:4] for i in A if i < 7]).det())
        normal = [-t for t in u] + [1]
        assert current == [x * det * t for t in normal]
        tangent = [s - t for s, t in zip(v, u)]
        right_axes = [W[i][1][:4] for i in B if i < 7]
        beta = [int(fmpz_mat([axis[:4]] + right_axes).det()) for axis in UNIT[:4]]
        assert dot(normal, [book[z] for z in right]) == y * dot(beta, tangent)
        total += sign * dot(current, [book[z] for z in right])
    print("K currents and contractions", len(assignments), "direct half bracket", total)
    return total


# Three alternating low Hamiltonians and four symmetric low ordinary potentials.
# Each consecutive pair of digits is a two-dimensional determinant.
WORDS = (
    "030404121316252656",
    "010405121323252646",
    "020405121215243636",
    "030304121212254656",
    "040506121313242526",
)
GRAPHS = [tuple(zip(map(int, s[::2]), map(int, s[1::2]))) for s in WORDS]
ROWS = (
    ((-2, 1), (-1, 2), (-2, 0), (-1, -2), (0, 1), (1, -1), (5, -1)),
    ((1, 2), (-1, 2), (-1, -1), (0, -1), (-2, 1), (1, 1), (2, -4)),
    ((-2, 0), (2, 2), (0, -1), (0, -1), (-1, 2), (-2, -1), (3, -1)),
    ((0, -2), (1, 2), (-1, -1), (0, 1), (-1, 0), (1, 2), (0, -2)),
    ((-1, 0), (-1, 2), (0, 1), (-1, 0), (1, -2), (0, 1), (2, -2)),
)


@lru_cache(None)
def orders():
    return [
        (a + b, (-1) ** sum(i > j for i, j in combinations(a, 2)))
        for a in permutations(range(3))
        for b in permutations(range(3, 7))
    ]


def entry(W, G):
    values = [[area(p, q) for q in W] for p in W]
    total = 0
    for order, x in orders():
        for i, j in G:
            x *= values[order[i]][order[j]]
        total += x
    return total


def insertion(W, G):
    return sum(entry((W[i],) + W[:i] + W[i + 1 :], G) for i in range(2, 7))


def differential(W, G):
    total = 0
    for i, j in combinations(range(8), 2):
        if i >= 4:
            continue
        k = tuple(x + y for x, y in zip(W[i], W[j]))
        rest = tuple(z for r, z in enumerate(W) if r not in (i, j))
        if j < 4:
            total += (-1) ** (i + j - 1) * area(W[i], W[j]) * entry((k,) + rest, G)
        else:
            total += (-1) ** i * area(W[i], W[j]) * entry(rest + (k,), G)
    return total


def lifted_boundary(folder):
    # Use the 223 columns on the five balanced lists in ROWS.
    data = json.loads((HERE / "eleventh.json").read_text())
    lines = []
    for name in ("left", "right", "pairs"):
        book = data[name]
        lines.append(str(len(book)))
        lines.extend(" ".join(map(str, t)) for t in book)
    lines.append(str(len(ROWS)))
    edges = sorted(combinations(range(11), 4), key=lambda I: sum(1 << i for i in I))
    for P in ROWS:
        p = [q + (0, 0) for q in P] + [(0, 0, x, y) for x, y, h in HIGH]
        assert not any(map(sum, zip(*p)))
        values = [int(fmpz_mat([p[i] for i in I]).det()) for I in edges]
        assert max(map(abs, values)) <= 64
        lines.append(" ".join(map(str, values)))
    exe = folder / "eleven"
    subprocess.run(
        ["clang++", "-O3", "-std=c++17", HERE / "eleventh.cpp", "-o", exe], check=True
    )
    raw = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    coefficients = list(map(Fraction, data["coefficients"]))
    values = [dot(coefficients, map(int, r.split())) for r in raw.splitlines()]
    assert len(values) == 5
    D = fmpz_mat([HIGH[i] for i in range(3)]).det()
    rhs = [-int(D) * area(P[0], P[1]) * x for P, x in zip(ROWS, values)]
    matrix = fmpz_mat([[insertion(P, G) for G in GRAPHS] for P in ROWS])
    print("Ward determinant", matrix.det())
    inv = matrix.inv()
    c = [sum(Fraction(str(inv[i, j])) * rhs[j] for j in range(5)) for i in range(5)]
    out = [differential(TEST, G) for G in GRAPHS]
    print("low action", *c)
    print("differential row", *out)
    value = dot(c, out)
    print("boundary", value)
    return value


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    W = waves()
    parts = [scalar_sewing(g, W) for g in range(1, 4)]
    print("rank 5 sewings", *parts, "sum", sum(parts))
    with TemporaryDirectory() as build:
        path = Path(build)
        assert direct_half_bracket(path, W) == parts[1]
        assert lifted_boundary(path) == sum(parts) == Fraction(2374272, 25)
