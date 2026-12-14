"""Cross-check the four-loop symmetry source using matrix-unit cycles."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path
import json, runpy
from hashlib import sha256

HERE = Path(__file__).resolve().parent
review = runpy.run_path(str(HERE / "2026-12-13-cartan-four.py"))
import resolve

q = review["q"]
SOURCE = ((1, 0), (0, 1), (1, -2), (-2, 1))
POINT = (3, 8, 5, 7, 11, 13, 17, 1, 19)


def matrix_units(m, double):
    # Input colours listed by label, not graph slot.
    a, b = [i for i in range(1, 4) if i != m]
    if double:
        return {0: (0, 1), m: (1, 0), a: (2, 3), b: (3, 2)}
    return {0: (0, 1), a: (1, 2), m: (2, 3), b: (3, 0)}


def match(word, order, mat):
    return all(
        mat[order[i]][1] == mat[order[j]][0] for i, j in zip(word, word[1:] + word[:1])
    )


def raw(red):
    edges = [tuple(sorted(e)) for c in red.chains for e in zip(c, c[1:])]
    assert len(edges) == len(set(edges)) == 13
    colors = review["tensor"](red)
    symbols = Counter()
    for order in permutations(range(4)):
        src = [SOURCE[i] for i in order]
        density, factor, U = q.unintegrated_density(red, POINT, src)
        marks, U2 = q.mark_polynomials(red, src, POINT)
        assert U == U2
        scale = (
            F(U) ** 7
            * factor
            * q.SCALE
            * review["sign"](order)
            / prod(POINT[e] for e, j, k in red.interior)
        )
        values = {
            (i, j): review["intval"](
                red.integrate_polynomial(density * marks[i] * marks[j]) * scale
            )
            for i, j in q.PAIRS
        }
        for (trace, rank), entries in colors.items():
            for m in range(1, 4):
                mat = matrix_units(m, rank % 2)
                if not all(match(w, order, mat) for w in trace):
                    continue
                for pair, v in entries.items():
                    if pair not in values:
                        continue
                    a = F(values[pair] * v)
                    if pair[0] == pair[1]:
                        symbols[m, rank] -= a / 2
                        symbols[m, rank + 2] -= 3 * a / 20
                    else:
                        symbols[m, rank + 2] -= a / 4
    return symbols


def inspect(i):
    red = q.Reduction(q.graphs[i])
    z = raw(red)
    sums = [sum(z[m, d] for m in range(1, 4)) for d in range(7)]
    assert sums[0] == 0 and sums[1] == 6 * sums[2]
    assert all(z[m, 0] + z[m, 1] == sums[1] / 3 for m in range(1, 4))
    q.POINT = POINT
    checks = 0
    half = Counter()
    for src, channels in resolve.modes(i):
        for ((kind, d, g), _), v in zip(
            channels, q.reference(red, src, channels), strict=True
        ):
            checks += 1
            half[kind, d] += F(g * v, 10)
    assert all(half["sum", d] == sums[d] for d in range(2, 7))
    assert all(half["matching", d] == z[1, d] for d in (3, 5))
    raw_rows = [[m, d, str(z[m, d])] for m in range(1, 4) for d in range(7)]
    digest = sha256(json.dumps(raw_rows, separators=(",", ":")).encode()).hexdigest()
    return dict(graph=i, checks=checks, digest=digest, sums=list(map(str, sums)))


from sympy import Matrix, Rational, symbols, sympify
from flint import nmod_mat

DIR = review["SRC"]
OLD = DIR.parent
ORDER = (0, 2, 3, 4, 5, 6)
COLS = [(d, j) for d in ORDER for j in range(4) if (d, j) != (0, 3)]


def basis(src, m):
    def p(i):
        return src[0 if i == 0 else (i + m - 2) % 3 + 1]

    def b(i, j):
        (x, y), (u, v) = p(i), p(j)
        return x * v - y * u

    # Tree expression for D in the cyclic order 0,m,m+1,m+2.
    D = b(0, 2) ** 6 + b(1, 3) ** 6 - b(0, 3) ** 6 - b(1, 2) ** 6
    x, y, z = b(0, 1), b(0, 2), b(1, 2)
    u, v, w = (x + y - z) ** 2, (x + y + z) ** 2, (-x + y + z) ** 2
    return Matrix(
        [
            D,
            u * (v - w) * (u + v + w),
            (v - w) * (u * (v + w) + v * w),
            (u - v) * (v - w) * (w - u),
        ]
    )


def system():
    t = symbols("t")

    def vel(x, y):
        return [(x * t, y * t), (1, 0), (0, 1), (-1 - x * t, -1 - y * t)]

    cart = -basis(vel(1, 0), 2).diff(t).subs(t, 0)
    assert cart == -basis(vel(0, -1), 1).diff(t).subs(t, 0)
    probes = dict(
        cartan=cart,
        paired=basis([(1, 0), (-1, 0), (0, 1), (0, -1)], 2),
        cyclic=basis([(1, 0), (0, 1), (1, 1), (-2, -2)], 2),
        matching=basis(SOURCE, 1),
        sum=sum((basis(SOURCE, m) for m in range(1, 4)), Matrix.zeros(4, 1)),
    )
    rows = [("sum", i) for i in range(2, 7)]
    rows += [
        (k, i)
        for i in ORDER
        for k in ("paired", "cartan", "matching" if i % 2 else "cyclic")
    ]
    A = Matrix([[probes[k][j] if d == i else 0 for d, j in COLS] for k, i in rows])
    levels = ["paired", "cyclic", "cartan", "sum", "matching"]
    for j, r in enumerate((6, 10, 16, 21, 23), 1):
        indices = [i for i, (k, _) in enumerate(rows) if k in levels[:j]]
        assert A[indices, :].rank() == r
    assert abs(A.det()) == 1536**4 * 18432**2 * 2304**5
    return rows, A


def read(path):
    return json.loads(path.read_text())


def jets(cases):
    # Group the derivative at each graph directly as polynomials in rank.
    N, u = symbols("N pi2")

    def poly(text):
        return sympify(text.replace("^", "**"), locals={"N": N, "pi2": u})

    parts = {s: 0 for s in ("bare", "one", "pair", "square")}
    total = Counter()
    records = []
    for i, row in enumerate(cases["graphs"]):
        assert row["graph"] == i
        c = Counter()
        for typ, kind, d, num, a, b in row["rows"]:
            p = typ == "double"
            assert d % 2 == int(p)
            parts[kind] += num
            n = {"bare": 4, "one": 5}.get(kind, 6)
            factor = {"square": -(10 + 3 * N**2) / 20, "pair": -(N**2) / 4}.get(kind, 1)
            z = ((Rational(a) + u * Rational(b)) * factor * N**d).expand()
            total[n, int(p)] += z
            if n == 6:
                for k in range(7):
                    c[k] += z.coeff(N, k)
        assert c[0] + c[1] == 0
        records.append(
            [[sympify(c[i]).coeff(u, j) for j in range(2)] for i in range(7)]
        )
    assert len(records) == 50 and sum(parts.values()) == cases["weighted_scalar_orbits"]
    base = read(DIR / "cartan.json")
    for (n, p), x in total.items():
        assert x == poly(cases["four_loop"][str(n)][p])
        rem = poly(base[str(n)]["higher_without_unknowns"][p]) - x
        assert rem == (poly(cases["six_loop_without_unknowns"][p]) if n == 6 else 0)
    assert not poly(cases["four_loop"]["5"][1])
    return records, parts


def rank(rows, p):
    def mod(x):
        a, b = x.as_numer_denom()
        return (int(a) * pow(int(b), -1, p)) % p

    return nmod_mat([[mod(x) for x in r] for r in rows], p)


def probes(n):
    def unit(label):
        t = Matrix.zeros(n)
        if label == "H":
            t[0, 0], t[1, 1] = 1, -1
        else:
            a, b = map(int, label)
            t[a - 1, b - 1] = 1
        assert not t.trace()
        return t

    labels = {2: ("12 H 21 H",), 3: ("12 21 32 23", "12 32 21 23")}.get(
        n, ("12 23 34 41", "12 34 21 43")
    )
    srcs = [((1, 0), (0, 1), (i, i), (-1 - i, -1 - i)) for i in (1, 2, 3)]
    for j, key in enumerate(labels):
        a, b, c, d = map(unit, key.split())

        def tr(b, c, d):
            return (
                (a * (c * b * d + d * b * c)).trace(),
                (a * b).trace() * (c * d).trace(),
            )

        words = Matrix([tr(b, c, d), tr(c, d, b), tr(d, b, c)])
        for src in srcs + ([] if n == 3 and j else [SOURCE]):
            coeff = Matrix.hstack(*(basis(src, m) for m in range(1, 4))) * words

            def column(d, i):
                if d == 0:
                    return coeff[i, 0] - n * coeff[i, 1]
                if (d, i) == (2, 3):
                    return n**2 * coeff[i, 0] + 6 * n * coeff[i, 1]
                return n**d * coeff[i, d % 2]

            yield [column(d, i) for d, i in COLS]


def finite_sizes(grid, cert):
    # Each grid row is an integrated graph, each column a formal tensor.
    # Keep the two rational periods separately when specializing.
    p = 1000003
    parts = {n: Matrix(list(probes(n))) for n in range(2, 7)}
    first = Matrix.vstack(*(parts[n] for n in (3, 4, 5)))
    det = int(first.det(method="domain-ge"))
    assert (
        det
        == int(cert["probes_345"]["determinant"])
        == -(2**186) * 3**57 * 5**20 * 7**7
    )
    assert [parts[n].rows for n in (2, 3, 4)] == cert["alternating_rank"]
    results = []
    for mask in range(1, 32):
        sizes = [n for n in parts if (mask >> (n - 2)) & 1]
        mat = Matrix.vstack(*(parts[n] for n in sizes))
        l, b, c = sum(n >= 4 for n in sizes), int(3 in sizes), int(2 in sizes)
        expected = 3 * min(6, 2 * l + 2 * b + c) + min(5, 2 * l + b + c)
        actual = rank(mat.tolist(), p)
        realized = grid * rank(Matrix.diag(mat, mat).T.tolist(), p)
        real = int(actual.rank())
        split = int(realized.rank())
        assert real == expected and split == min(44, 2 * real)
        results.append([sizes, real, split])
    return dict(det_345=str(det), ranks=results)


def replay():
    tests, A = system()
    B = A.inv()
    derivatives = read(DIR / "four.json")
    probes, parts = jets(derivatives)
    ref = resolve.old_records()
    allgraph = []

    def lines(name):
        return [
            json.loads(t)["combined"] for t in (OLD / name).read_text().splitlines()
        ]

    pos, neg = lines("paired/quadratic_all.jsonl"), lines(
        "paired-extra/double_four.jsonl"
    )
    resolved = read(DIR / "resolve.json")
    check = 0
    for i, graph in enumerate(resolved["graphs"]):
        assert graph["graph"] == i
        prev = read(OLD / "quadratic" / f"graph{i:02d}.json")["combined"]
        entries = {
            (kind, d): [Rational(u), Rational(v)]
            for kind, d, num, u, v in graph["rows"]
        }
        for d in ORDER:
            entries["paired", d] = list(
                map(Rational, (neg if d % 2 else pos)[i][str(d)])
            )
            entries["cartan", d] = probes[i][d]
            if not d % 2:
                entries["cyclic", d] = list(map(Rational, prev[str(d)]))
        assert all(
            Rational(neg[i]["1"][c]) == -entries["paired", 0][c] for c in range(2)
        )
        measured = Matrix([entries.get(k, [0, 0]) for k in tests])
        sol = B * measured
        assert A * sol == measured
        production = resolve.decode(i, ref, derivatives["graphs"][i], graph)
        assert sol == Matrix([production[d][j] for d, j in COLS])
        allgraph.append(sol)
        check += sol.rows * sol.cols
    P = 1000000007
    minor = rank([s[:, 0] for s in allgraph[:23]], P)
    assert int(minor.det()) == 764570552
    ranks = [rank([s[:, i] for s in allgraph], 1000003).rank() for i in range(2)]
    combined = rank([list(s) for s in allgraph], 1000003)
    assert len(allgraph) == 50
    total = sum(allgraph, Matrix.zeros(23, 2))
    tensor = read(OLD / "tensor/components.json")["rows"]
    for d in range(7):
        for i in range(4):
            for k in range(2):
                if d == 0 and i == 3:
                    value = 0
                elif d == 1:
                    value = (
                        6 * total[COLS.index((2, 3)), k]
                        if i == 3
                        else -total[COLS.index((0, i)), k]
                    )
                else:
                    value = total[COLS.index((d, i)), k]
                assert value == Rational(resolved["signed_four_loop"][d][i][k])
                assert value + Rational(resolved["bare_six_loop"][d][i][k]) == Rational(
                    tensor[d][i][k]
                )
    cert = resolved["integrated_rank"]
    subset = cert["expanded"]["rows"]
    full = [list(s[:, 0]) + list(s[:, 1]) for s in allgraph]
    large = rank([full[i][:44] for i in subset], P)
    top = [i for i, s in enumerate(allgraph) if any(s[-4:, :])]
    assert top == cert["top_support"] == [0, 3, 12, 16, 23, 35]
    fixed = finite_sizes(rank(full, 1000003), resolved["fixed_rank"])
    topS = rank([list(s[-1, :]) for s in allgraph], 1000003)
    assert topS.rank() == 2
    assert (
        rank(
            [r[:19] + r[23:42] for i, r in enumerate(full) if i not in top], 1000003
        ).rank()
        == 38
    )
    assert int(large.det()) == cert["expanded"]["determinant"]
    assert ranks == [23, 23] and combined.rank() == 44
    assert abs(A.det()) == int(resolved["absolute_determinant"])
    return dict(
        first=int(minor.det()),
        large=int(large.det()),
        minor_prime=P,
        rank_prime=1000003,
        ranks=ranks,
        both=combined.rank(),
        tests=check,
        parts=parts,
        small=fixed,
        top=top,
        scalar_orbits=sum(row[2] for g in resolved["graphs"] for row in g["rows"]),
    )


def evidence(charts):
    data = read(DIR / "resolve.json")
    assert [r["checks"] for r in charts] == [r["checks"] for r in data["graphs"]]
    assert sum(r["checks"] for r in charts) == data["checks"] == 2996
    assembly = replay()
    assert assembly["scalar_orbits"] == data["scalar_orbits"] == 3889420
    return dict(assembly=assembly, point=POINT, charts=charts)


if __name__ == "__main__":
    charts = [inspect(i) for i in range(50)]
    print(json.dumps(evidence(charts), indent=2))
