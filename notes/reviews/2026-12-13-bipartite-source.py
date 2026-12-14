"""Direct star powers, Hessian moves, two-arm scalars and signed rank tests.
Run with no argument to solve positive leaves, or with a JSONL of [p, row]
extracted from periods.period at those leaves to reuse an external solve.
"""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from operator import itemgetter
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix
import sys, json

ROOT = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
HERE = ROOT / "bipartite"
sys.path.insert(0, str(HERE))
import complete


def read(path):
    return json.loads((ROOT / path).read_bytes())


def lines(path):
    return {
        tuple(p): tuple(map(Q, row))
        for p, row in map(json.loads, Path(path).read_bytes().splitlines())
    }


def edge(i, j):
    assert i != j
    return (i, j) if i < j else (j, i)


V = range(6)
D = ((0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)) + tuple(
    (i, j) for j in (4, 5) for i in range(j)
)
PERM = [
    itemgetter(*(D.index(edge(s[i], s[j])) for i, j in D))
    for s in permutations(V)
    if {edge(s[i], s[j]) for i, j in D[:4]} == set(D[:4])
]
assert len(PERM) == 16


@cache
def canon(p):
    return min(a(p) for a in PERM)


@cache
def strict(p):
    assert all(sum(u for u, bond in zip(p, D) if x in bond) == 26 for x in V)
    assert all(u % 2 == (i < 4) for i, u in enumerate(p))
    for S in SUBSETS:
        assert sum(p[i] for i in S[1]) < 13 * (S[0] - 1)


SUBSETS = [
    (r, tuple(D.index(b) for b in combinations(v, 2)))
    for r in (2, 3, 4)
    for v in combinations(V, r)
]


def finalize(d, y):
    for i in V:
        if i != y:
            d[edge(i, y)] = 26 - sum(d[edge(i, j)] for j in V if j not in (y, i))
    p = tuple(d[e] for e in D)
    strict(p)
    return canon(p)


@cache
def gamma(j):
    # Gamma(j/2) divided by sqrt(pi) when j is odd.
    if j in (1, 2):
        return Q(1)
    if j < 1:
        assert j % 2
        return 2 * gamma(j + 2) / j
    return (j - 2) * gamma(j - 2) / 2


def factors(num, den):
    return prod(map(gamma, num)) / prod(map(gamma, den)), sum(x % 2 for x in num) - sum(
        x % 2 for x in den
    )


@cache
def terms(power, excess):
    # Build the expansion by multiplying (x0+x1+x2) one step at a time.
    assert sum(power) == 26 + 2 * excess and 0 <= excess <= 4
    row = Counter({tuple(sum(power) // 2 - p for p in power): 1})
    for _ in range(excess):
        nextrow = Counter()
        for key, t in row.items():
            for j in range(3):
                nextrow[tuple(x + 1 - 2 * (i == j) for i, x in enumerate(key))] += t
        row = nextrow
    assert sum(row.values()) == 3**excess
    return row


def source(doc, v, r, s, A, B):
    t = {edge(*e): 13 - p for e, p in zip(doc["edges"], v)}
    assert sum(v) == 52 and all(0 < p < 13 for p in v)
    G = t[2, 7]
    assert r + s == 13 + G and r * s > 0 and not (r % 2 or s % 2)
    a = (t[2, 6], t[2, 8], r)
    b = (t[1, 7], t[3, 7], s)
    assert min(a[:2]) > 2 * A and min(b[:2]) > 2 * B
    core = {(0, 1): t[1, 6], (0, 2): t[1, 8], (1, 3): t[3, 6], (2, 3): t[3, 8]}
    base, wt = factors(tuple(t.values()) + (13 - G, r, s), (13, G, 13 - r, 13 - s))
    out = Counter()
    for (l, m), (h, n) in product(terms(a, A).items(), terms(b, B).items()):
        graph = Counter(core)
        for e, f in [(l, (1, 2, 4)), (h, (0, 3, 4))]:
            assert min(e[:2]) > 0 and max(e[:2]) < 13
            for j in range(3):
                graph[edge(f[j - 1], f[j - 2])] += e[j]
        assert sum(l[:2] + h[:2]) > 13
        ratio, count = factors(l + h, a + b)
        assert wt + count == 1
        out[finalize(graph, 5)] += base * m * n * ratio
    return trim(out)


def trim(row):
    return {p: c for p, c in row.items() if c}


def verify_cuts(doc):
    edges = [tuple(e) for e in doc["edges"]]
    assert set(map(lambda e: edge(*e), edges)) == set(product((1, 2, 3), (6, 7, 8)))
    bases = []
    for tree in combinations(range(9), 5):
        reached = {1}
        for _ in range(5):
            for i in tree:
                if reached.intersection(edges[i]):
                    reached.update(edges[i])
        if len(reached) == 6:
            bases.append(set(tree))
    assert len(bases) == 81
    minimum = 52
    for r in range(1, 9):
        for sub in combinations(range(9), r):
            val = 13 * min(len(set(sub) - b) for b in bases)
            m = min(sum(v[k] for k in sub) - val for v, *_ in doc["rows"])
            assert m > 0
            minimum = min(minimum, m)
    return minimum


def lap(p, z, i):
    inf = 9 - z
    g = dict(zip(D, p))
    u = g[edge(i, z)]
    rim = [j for j in range(4) if j != i]
    assert 4 <= u < 13 and all(g[edge(i, j)] < 11 for j in rim) and g[edge(i, inf)] < 13
    out = Counter()
    g[edge(i, z)] -= 2

    def add(c, shifts):
        if not c:
            return
        d = g.copy()
        for j, k, power in shifts:
            d[edge(j, k)] += power
        target = finalize(d, inf)
        assert target[-1] == p[-1] + 2
        out[target] += Q(c, (u - 2) * (u - 13))

    for j in rim:
        v = g[edge(i, j)]
        add(v * (v - 11), [(i, j, 2)])
    for j, k in combinations(rim, 2):
        v = g[edge(i, j)] * g[edge(i, k)]
        add(v, [(i, j, 2)])
        add(v, [(i, k, 2)])
        add(-v, [(i, j, 2), (i, k, 2), (j, k, -2)])
    return trim(out)


def div(p, x, y, j):
    g = dict(zip(D, p))
    row = Counter()
    row[p] = 26 - 2 * g[edge(x, y)]
    for h in V:
        if h in (x, y, j):
            continue
        v = g[edge(x, h)]
        if not v:
            continue
        row[p] -= v
        for e, c in [(edge(y, h), v), (edge(x, y), -v)]:
            d = g.copy()
            d[edge(x, h)] += 2
            d[e] -= 2
            row[finalize(d, j)] += c
    coeff = row.pop(p)
    return {q: Q(-v, coeff) for q, v in row.items() if v}


def audit(doc):
    cases, seen, _ = complete.audit()
    star = {}
    for v, rs in cases.items():
        for k, row in rs:
            exp = source(doc, v, *k)
            assert exp == row
            star.setdefault(v, []).append(exp)
    signed = {}
    for p, choice in seen.items():
        strict(p)
        exp = (lap if len(choice) == 2 else div)(p, *choice)
        direct = Counter()
        for q, c in complete.step(p)[1]:
            direct[canon(q)] += c
        assert trim(direct) == exp
        signed[p] = exp
    leaves = {p for weights in star.values() for r in weights for p in r if p[-1] >= 0}
    leaves.update(q for r in signed.values() for q in r if q[-1] >= 0)
    assert len(leaves) == 3405
    if len(sys.argv) > 1:
        values = lines(sys.argv[1])
    else:
        import periods

        periods.interior()
        values = {p: periods.period(p) for p in sorted(leaves)}
    assert set(values) == leaves

    def merge(r):
        return tuple(sum(c * values[p][i] for p, c in r.items()) for i in range(10))

    for p, row in signed.items():
        values[p] = merge(row)
    answer = {}
    for v, rows in star.items():
        candidates = {merge(row) for row in rows}
        assert len(candidates) == 1
        a, b, c, d, e, f, h, i, j, k = candidates.pop()
        assert not any((a, e, f, h)) and 2 * i + 21 * j == 0
        answer[v] = (b, c, i, j, k, d)
    stats = dict(
        stars=sum(map(len, star.values())),
        continued=sum(max(k[:2]) > 13 for rs in cases.values() for k, _ in rs),
        strict_cuts=len(doc["rows"]) * 510,
        smallest_margin=verify_cuts(doc),
        negative_magnitudes=Counter(-p[-1] for p in signed),
        laplacians=sum(len(v) == 2 for v in seen.values()),
        divergences=sum(len(v) == 3 for v in seen.values()),
        leaves=len(leaves),
    )
    return answer, stats


@cache
def bounds():
    n = 184

    def at(x):
        return sum(Q((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(n))

    pi = 16 * at(5) - 4 * at(239)
    log2 = sum(Q(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))

    def euler(d, a):
        row = [Q(1, (1 + a * j) ** d) for j in range(n)]
        val = 0
        for j in range(n):
            val += row[0] / 2 ** (j + 1)
            row = [x - y for x, y in zip(row, row[1:])]
        return val

    vals = [
        Q(1),
        pi**2,
        4 * euler(3, 1) / 3,
        pi**2 * log2,
        4 * euler(4, 2) + pi**2 * euler(2, 2) / 6,
        pi**4,
    ]
    s = 10**46
    return [Q(int(x * s), s) for x in vals], Q(2, s)


def signed(row):
    values, eps = bounds()
    if not any(row):
        return 0, Q(0)
    z = sum(a * b for a, b in zip(values, row, strict=True))
    margin = abs(z) - eps * sum(map(abs, row))
    assert margin > 0
    return (1 if z > 0 else -1), margin


def profile(rows):
    return [signed(row)[0] for row in rows]


def minor(rows):
    mat = Matrix(rows)
    rank = mat.rank()
    picked = []
    for i in reversed(range(len(rows))):
        if Matrix([rows[j] for j in picked + [i]]).rank() > len(picked):
            picked.append(i)
        if len(picked) == rank:
            break
    for cols in combinations(range(6), rank):
        z = Matrix([[rows[j][c] for c in cols] for j in picked]).det()
        if z:
            return dict(rank=rank, rows=picked, columns=cols, det=str(z))
    raise ValueError()


def mul(coeff, a, b):
    for i in range(6):
        b[i] += coeff * a[i]


def frame(poly, points):
    def det(i, j):
        x, y = points[i]
        u, v = points[j]
        return x * v - y * u

    row = [Q(0)] * 6
    for (i, j), t in poly.items():
        mul(det(0, 1) ** (6 - i - j) * det(3, 2) ** i * det(0, 2) ** j, t, row)
    return row


def testcolor(poly):
    colors = read("census/six_loop_colors.json")
    graphs = read("census/graphs_10.json")
    result = {}
    labels = {}
    # Direct multiplication of test matrix units. The even terms live in
    # one trace; odd terms on the paired frame live in the double trace.
    for key, pairs, base, divisor in [
        (
            "old",
            [(1, 2), (2, 3), (3, 4), (4, 1)],
            [(1, 0), (0, 1), (1, 1), (-2, -2)],
            64,
        ),
        (
            "pair",
            [(1, 2), (2, 3), (3, 4), (4, 1)],
            [(1, 0), (-1, 0), (0, 1), (0, -1)],
            2,
        ),
        (
            "double",
            [(1, 2), (3, 4), (2, 1), (4, 3)],
            [(1, 0), (-1, 0), (0, 1), (0, -1)],
            2,
        ),
    ]:
        result[key] = [[Q(0)] * 6 for _ in range(7)]
        for obj, terms in poly.items():
            divisor0 = graphs[obj]["aut"] * divisor
            for perm in permutations(range(4)):
                sign = (
                    prod((perm[j] - perm[i]) for i, j in combinations(range(4), 2))
                    // 12
                )
                val = frame(terms, [base[k] for k in perm])
                if key == "old":
                    labels.setdefault(str(obj), {})["".join(map(str, perm))] = list(
                        map(str, val)
                    )

                def trace(word):
                    a, b = pairs[perm[word[0]]]
                    for u in word[1:]:
                        x, y = pairs[perm[u]]
                        if b != x:
                            return 0
                        b = y
                    return int(a == b)

                for rec in colors[obj]["bare"]:
                    if not all(trace(t) for t in rec["trace"]):
                        continue
                    for j, n in rec["rank_coefficients"]:
                        mul(Q(sign * n, divisor0), val, result[key][j])
    assert not any(any(x) for x in result["old"][1::2])
    pair = result["pair"]
    assert not any(any(x) for x in pair[1::2] + result["double"][::2])
    pair[1::2] = result["double"][1::2]
    shift = [r.copy() for r in pair[2::2]]
    for j, c in ((0, Q(-13, 6)), (3, -1), (5, -20)):
        mul(c, pair[j], shift[0])
    assert all(u + v == 0 for u, v in zip(pair[0], pair[1]))
    return result["old"][::2], pair, shift, labels


def downstream(doc, answer):
    assert answer == lines(HERE / "periods.jsonl")
    archive = read("bipartite/evaluate.json")
    assert set(profile(answer.values())) == {1}
    assert Matrix(list(answer.values())).rank() == 5
    rows = [[Q(0)] * 6 for i in range(22)]
    for v, *arr in doc["rows"]:
        for i, c in enumerate(t for group in arr for t in group):
            mul(Q(c), answer[tuple(v)], rows[i])
    assert Matrix(rows[:18]).rank() == 3
    graph = {
        i
        + 59: {
            tuple(e): z for e, z in zip(doc["basis"], rows[6 * i : 6 * i + 6]) if any(z)
        }
        for i in range(3)
    }
    assert {
        str(i): [[*a, *map(str, t)] for a, t in r.items()] for i, r in graph.items()
    } == archive["polynomial"]
    old, pair, shift, labels = testcolor(graph)
    assert labels == archive["original_values"]
    assert old == [[x / 64 for x in r] for r in rows[-4:]]

    def load(archive, key):
        return [list(map(Q, r)) for r in archive[key].values()]

    assert old == load(archive, "original_divided_by_64")
    assert pair == load(archive, "paired_divided_by_two")
    assert shift == load(archive, "shifted_increment")
    for fname, inits, expected in [
        ("paired/contacts.json", 0, pair[::2]),
        ("paired-extra/shift.json", 2, shift),
    ]:
        replay = [[Q(0)] * 6 for _ in expected]
        for v, row in read(fname)["mixed"]["59"]:
            for k, a in row:
                if k >= inits and k % 2 == 0:
                    mul(Q(a), answer[tuple(v)], replay[(k - inits) // 2])
        assert replay == expected
    assert profile(old) == [-1, -1, -1, 0] and profile(shift) == [1, -1, 0]
    products = [[], [], [], []]
    totals = [[[Q(0)] * 6 for _ in group] for group in (old, shift)]
    for folder in ("aligned", "unaligned", "bipartite"):
        data = read(folder + "/evaluate.json")

        def pad(row):
            t = list(map(Q, row))
            if folder == "aligned":
                return t[:2] + [0] * 3 + t[2:]
            if folder == "unaligned":
                return t + [0]
            return t

        groups = [
            [pad(row) for row in data["original_divided_by_64"].values()],
            [pad(row) for row in data["shifted_increment"].values()],
            [pad(s) for r in data["original_values"].values() for s in r.values()],
            [pad(s[2:]) for r in data["polynomial"].values() for s in r],
        ]
        for k, group in enumerate(groups):
            products[k].extend(group)
            if k < 2:
                for source, target in zip(group, totals[k], strict=True):
                    mul(1, source, target)
    union = {
        key: minor(group)
        for key, group in zip(("old", "shift", "labels", "polynomial"), products)
    }
    assert all(s["rank"] == 5 for s in union.values())
    combined = [
        sum(v[i] * n for v, n in zip(totals[0], (57, -576, 64512, -266240)))
        for i in range(6)
    ]
    assert signed(combined)[0] == -1
    assert [Matrix(x).rank() for x in totals] == [4, 3]
    assert list(map(profile, totals)) == [[-1, -1, -1, -1], [1, -1, -1]]
    return dict(
        least_at_24=int(min(signed(r)[1] for r in answer.values()) * 10**24),
        scalar=minor([answer[k] for k in sorted(answer)]),
        kinematic=minor(rows[:18]),
        signs=dict(original=profile(old), paired=profile(pair), shifted=profile(shift)),
        nine=dict(
            union=union,
            original=list(map(lambda x: list(map(str, x)), totals[0])),
            shifted=list(map(lambda x: list(map(str, x)), totals[1])),
            ranks=list(map(minor, totals)),
            signs=list(map(profile, totals)),
            combination_lower_magnitude_x1e24=int(signed(combined)[1] * 10**24),
        ),
    )


if __name__ == "__main__":
    doc = read("six-core/two.json")["59"]
    answer, stats = audit(doc)
    print(json.dumps(dict(source=stats, physical=downstream(doc, answer)), indent=2))
