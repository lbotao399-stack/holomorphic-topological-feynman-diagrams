"""Independent jet-basis counts and evaluations at principal weight five."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

indices = tuple(range(5))
zero = (0,) * 5
unit = tuple(tuple(int(i == j) for i in indices) for j in indices)
folder = Path(__file__).resolve().parents[2] / "explore/sugra-11d-qme/curvature-coupling/second-order"


def add(a, b, c=1):
    return tuple(x + c * y for x, y in zip(a, b))


def monomials(d):
    for word in combinations_with_replacement(indices, d):
        yield tuple(word.count(i) for i in indices)


def sign(I):
    if len(set(I)) != len(I):
        return 0
    return (-1) ** sum(a > b for i, a in enumerate(I) for b in I[i + 1 :])


def vector_basis(order):
    # Divergence in the first coordinate is uniquely soluble by a primitive.
    for p, i in product(monomials(order), indices):
        if i == 0 and p[0]:
            continue
        v = {(p, i): p[0] + 1}
        if p[i]:
            q = add(add(p, unit[i], -1), unit[0])
            v[q, 0] = -p[i]
        yield add(p, unit[i], -1), v


def exterior(alpha):
    # exterior derivative of one homogeneous polynomial 1-form
    d = Counter()
    for (p, i), x in alpha.items():
        for j, n in enumerate(p):
            if n and j != i:
                d[add(p, unit[j], -1), min(i, j), max(i, j)] += x * n * (1 if j < i else -1)
    return {a: x for a, x in d.items() if x}


def form_basis(order):
    # At fixed monomial content remove a single primitive coordinate, using d of a scalar.
    for content in monomials(order + 2):
        for i in [i for i, x in enumerate(content) if x][1:]:
            yield content, exterior({(add(content, unit[i], -1), i): 1})


def to_vector(f):
    # Contract dp dq wedge f into the ordered five-volume.
    return {(p, 9 - i - j): v * sign((9 - i - j, i, j)) for (p, i, j), v in f.items() if i >= 2}


def to_form(v):
    return exterior({(p, 1 - i): x * (1 - 2 * i) for (p, i), x in v.items() if i <= 1})


def rank(columns):
    # Fraction-free elimination.
    pivots = {}
    for c in columns:
        while c:
            i = min(c)
            if i not in pivots:
                pivots[i] = c
                break
            b = pivots[i]
            d = {j: c.get(j, 0) * b[i] - b.get(j, 0) * c[i] for j in c.keys() | b.keys()}
            c = {j: v for j, v in d.items() if v}
    return len(pivots)


def linear():
    rows = []
    for j in range(6):
        X = [x for w, x in vector_basis(j)]
        F = [f for w, f in form_basis(j)]
        A = list(map(to_form, X))
        B = list(map(to_vector, F))
        assert all(not to_vector(a) for a in A)
        assert all(not to_form(b) for b in B)
        a = rank(A)
        b = rank(B)
        c = rank(to_form(x) for w, x in vector_basis(j + 1))
        assert a + b + j + 2 == len(X)
        assert b + c == len(F)
        if j == 1:
            assert a == 7
        rows.append([j, len(X), len(F), a, b])
    return rows


@cache
def basis(t):
    if t == -1:
        return tuple(tuple(-i for i in u) for u in unit)
    if t == -2:
        return tuple(add(a, b) for a, b in combinations(basis(-1), 2))
    if t % 2:
        return tuple(w for w, x in vector_basis((t + 1) // 2))
    return tuple(w for w, f in form_basis(t // 2))


@cache
def powers(t, n):
    series = [Counter({zero: 1})] + [Counter() for _ in range(n)]
    for u in basis(t):
        for i in (range(n, 0, -1) if t % 2 else range(1, n + 1)):
            for a, c in series[i - 1].items():
                series[i][add(a, u)] += c
    return series[n]


def dimension(jets):
    weights = {zero: 1}
    for t, n in Counter(jets).items():
        values = Counter()
        for u, c in powers(t, n).items():
            for v, d in weights.items():
                values[add(u, v)] += c * d
        weights = values
    # Take constant term after multiplying by positive roots.
    total = sum(next(iter(weights)))
    assert total % 5 == 0
    shifted = Counter({(total // 5,) * 5: 1})
    for a, b in combinations(unit, 2):
        shifted.subtract({add(w, add(a, b, -1)): c for w, c in shifted.items()})
    return sum(c * weights.get(w, 0) for w, c in shifted.items())


def support():
    counts = []
    for jets_len in range(6):
        for jets in combinations_with_replacement(range(2, 7), jets_len):
            for n in range(3, 6):
                b = 2 * n - 5 - sum(t - 1 for t in jets)
                if b >= 0:
                    counts.append(
                        [
                            n + jets_len - 10 - b,
                            n,
                            b,
                            list(jets),
                            dimension((-1,) * n + (-2,) * b + jets),
                        ]
                    )
    counts.sort()
    return counts


def planar():
    # Unrestricted Lie algebra chains, including the three linear vector fields.
    # A diagonal linear field contracts every nonzero torus weight.
    hamiltonians = tuple((n - i, i) for n in range(1, 7) for i in range(n + 1))
    chains = []

    def extend(I, w, h):
        if w == 2 and h == 0:
            chains.append(I)
        start = hamiltonians.index(I[-1]) + 1 if I else 0
        for p in hamiltonians[start:]:
            if w + sum(p) - 2 > 2:
                break
            extend(I + (p,), w + sum(p) - 2, h + p[0] - p[1])

    extend((), 0, 0)
    order = {c: i for i, c in enumerate(chains)}

    def boundary(I):
        col = Counter()
        for i, j in combinations(range(len(I)), 2):
            a, b = I[i]
            c, d = I[j]
            q = (a + c - 1, b + d - 1)
            if a * d == b * c or q == (0, 0):
                continue
            rest = (q,) + tuple(v for t, v in enumerate(I) if t != i and t != j)
            s = sign(tuple(hamiltonians.index(v) for v in rest))
            if s:
                col[order[tuple(sorted(rest, key=hamiltonians.index))]] += (
                    (-1) ** (i + j) * s * (a * d - b * c)
                )
        return {j: v for j, v in col.items() if v}

    matrix = list(map(boundary, chains))
    for col in matrix:
        square = Counter()
        for j, v in col.items():
            for i, x in matrix[j].items():
                square[i] += x * v
        assert not any(square.values())
    counts = Counter(map(len, chains))
    ranks = {j: rank(col for c, col in zip(chains, matrix) if len(c) == j) for j in counts}
    assert all(counts[j] == ranks[j] + ranks.get(j + 1, 0) for j in counts)
    return [[j, counts[j], ranks[j]] for j in sorted(counts)]


if __name__ == "__main__":
    rows = support()
    assert rows == json.loads((folder / "five.json").read_text())["support"]
    print(
        json.dumps(
            {
                "columns": ["j", "vectors", "closed_forms", "to_form", "to_vector"],
                "linear": linear(),
                "planar_columns": ["degree", "weight_zero_chains", "boundary_rank"],
                "planar": planar(),
                "support_profiles": len(rows),
                "nonzero_support": [a for a in rows if a[-1]],
            },
            indent=2,
        )
    )
