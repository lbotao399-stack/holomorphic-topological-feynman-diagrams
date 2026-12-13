"""Independent two-arm chart, offset moments, physical sign and rational bound."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations
from math import isqrt, gcd, lcm, factorial as fac, prod
from pathlib import Path
from runpy import run_path
import json, sys
from flint import fmpq as Q, fmpq_mpoly_ctx, fmpq_mat as Matrix
import networkx as nx

# Shared original-graph checks. No integrated table is loaded here.
shared = run_path(str(Path(__file__).with_name("2026-12-13-single-arm.py")))
GRAPHS, TARGET, check, gamma, density, samples, signs, trace = (
    shared[k] for k in ("GRAPHS", "TARGET", "check", "gamma", "density", "samples", "signs", "trace")
)
from two import geometry
from single_base import build


def jensen(poly, tree, d):
    """Evaluate the mass and first U moment in the chart max(t)=1."""

    def mass(P, m):
        out = [Q(0)] * 9
        for exps, c in P.terms():
            den = [
                22 * (2 * int(a) + 2 + (i < 2)) - 2 * m * (d if i < 2 else 1)
                for i, a in enumerate(exps)
            ]
            check(min(den) > 0, "auxiliary integrability")
            x = 44**8 * c / prod(den)
            for j in range(9):
                out[j] += x * den[j]
        return out

    m = mass(poly, 13)
    s = mass(poly * tree, 15)
    total = Q(0)
    for u, v in zip(m, s):
        check(u > 0 and v > 0, "positive mass")
        y = v / u
        n = Q(1 + isqrt(int(y * 10000)), 100)
        # 1/sqrt(y)>=2n/(y+n^2)
        total += u * 2 * n / (y + n * n) / y**6
    return total


CTX = fmpq_mpoly_ctx.get(tuple("t" + str(i) for i in range(9)))


def maps(edges):
    vertices = sorted(set(sum(edges, ())))
    lookup = {frozenset(e): i for i, e in enumerate(edges)}
    out = []
    for p in permutations(vertices):
        f = dict(zip(vertices, p))
        pp = tuple(lookup.get(frozenset((f[x], f[y]))) for x, y in edges)
        if None not in pp and set(pp[:2]) == {0, 1}:
            out.append(pp)
    return out


def cofactor(edges):
    result = Counter()
    for tree in combinations(range(1, 9), 5):
        g = nx.Graph(edges[j] for j in tree)
        if len(g) != 6 or not nx.is_tree(g):
            continue
        row = nx.shortest_path(g, *edges[0])
        for ij in zip(row, row[1:]):
            if set(ij) == set(edges[1]):
                powers = tuple(int(j > 0 and j not in tree) for j in range(9))
                result[powers] += -1 if ij == edges[1] else 1
    return CTX.from_dict(result)


def certify(block, base, U):
    edges = tuple(map(tuple, block["edges"]))
    sym = maps(edges)
    coeffs = Counter()
    for row in block["rows"]:
        key = tuple((p - 2 - (i < 2)) // 2 for i, p in enumerate(row[0]))
        check(
            min(key) >= 0 and sum(key) == 16 and all(p % 2 == (i < 2) for i, p in enumerate(row[0])),
            "weights",
        )
        w = sum(n * Q(c) for n, c in zip((57, -576, 64512, -266240), row[-1]))
        for p in sym:
            coeffs[tuple(key[j] for j in p)] -= w / len(sym)
    poly = CTX.from_dict({a: c for a, c in coeffs.items() if c})
    low = cofactor(edges)
    a, b = CTX.gens()[:2]
    quotient, rem = divmod(poly, (a * b * low) ** 2)
    check(not rem and min(quotient.coeffs()) > 0, "positive quotient")
    ratio = Q(gcd(*(int(c.p) for c in quotient.coeffs())), lcm(*(int(c.q) for c in quotient.coeffs())))
    tree = CTX.from_dict(
        {
            tuple(int(j not in subset) for j in range(9)): 1
            for subset in combinations(range(9), 5)
            if nx.is_tree(nx.Graph(edges[j] for j in subset))
        }
    )
    check(tree == CTX.from_dict(U.to_dict()) and len(tree) == block["trees"], "tree count")
    bound = jensen(poly, tree, 4)
    check(len(tree) <= 81 and set(low.coeffs()) <= set((Q(1), Q(-1))), "box")
    floor = sum(1 if x > 0 else -Q(4, 3) ** 3 for x in low.coeffs())
    original = floor**2 * sum(quotient.coeffs()) / (3**8 * 16**13)
    report = json.loads((TARGET / "two_sign.json").read_text())
    ref = next(v for v in report["cases"] if v["base"] == base)
    check(floor > 0 and str(original) == ref["lower_bound"] and original < bound, "box bound")
    check(
        ref["factor"] == str(ratio)
        and ref["histogram"] == dict(Counter(str(x / ratio) for x in quotient.coeffs())),
        "normalization",
    )
    return dict(
        lower_bound_over_10_to_10=int(bound * 10**10),
        automorphisms=len(sym),
        weighted_terms=len(poly),
        cofactor_terms=len(low),
        positive_terms=len(quotient),
        content=str(ratio),
    )


def shape(index, edges):
    paths = GRAPHS[index]["chains"]
    flags = []
    for (a, d), (b, c) in zip(edges, ((0, 9), (4, 5))):
        for i, j in ((a, b), (c, d)):
            check([i, j] in paths or [j, i] in paths, "lead")
        direct, other = [p for p in paths if (p[0], p[-1]) == (b, c)]
        check(len(direct) + len(other) == 6 and len(direct) in (2, 3), "path")
        flags.append(len(direct) == 3)
    check(all(list(e) in paths for e in edges[2:]), "ordinary")
    return tuple(flags)


def original_test(index, edges, formula, flags, n, sample):
    T, arms, tails, p = sample
    arms = [[Q(str(v)) for v in row] for row in arms]
    tails = [Q(str(v)) for v in tails]
    lengths = {frozenset(edge): Q(t) for edge, t in zip(edges, T)}
    direct = defaultdict(list)
    metric = jac = scale = Q(1)
    for (a, d), (b, c), (x, s, u), flag in zip(edges, ((0, 9), (4, 5)), arms, flags):
        R = lengths.pop(frozenset((a, d)))
        lengths[frozenset((a, b))] = R * (1 - x - s)
        lengths[frozenset((c, d))] = R * s
        A, B = direct[b, c] = [x * R / u, x * R / (1 - u)]
        metric *= A + B
        jac *= R**2 * A * B / (u * (1 - u) * x * R)
        scale *= (A + B) * (-u * (1 - u) if flag else u * u)
    ts = []
    for path in GRAPHS[index]["chains"]:
        e = path[0], path[-1]
        R = direct[e].pop(0) if e in direct else lengths.pop(frozenset(e))
        grid = [1] + [tails[j - 10] for j in path[1:-1]] + [0]
        ts.extend(R * (i - j) for i, j in zip(grid, grid[1:]))
        jac *= R ** (len(path) - 2)
    check(not lengths and not any(direct.values()) and min(ts) > 0 and len(ts) == 19, "raw chart")
    actual, full = density(index, ts, p, omit=3 * n + 2)
    U, q, polys = formula
    root = int(U(*T))
    check(root * metric == full and q == 6, "determinant factor")

    def wedge(x, y):
        return x[0] * y[1] - x[1] * y[0]

    det = wedge(p[0], p[1])
    c = Q(wedge(p[3], p[2]), det)
    d = Q(wedge(p[0], p[2]), det)
    m, l, r, v = tails
    (x, s, u), (y, t, h) = arms
    z, w = x * (m - l), s + x * l
    f, g = y * c * (r - v), y * (d * (r - v) - v) - t
    top = sum(
        int(poly(*T)) * z**i * f ** (j - 1) * (z * g - w * f) ** k for (i, j, k), poly in polys.items()
    )
    raw = -scale * det**6 * c * c * (m - l) * (r - v) * T[0] * T[1] * top / (8 * root**q)
    check(raw and abs(raw) == abs(actual * jac), ("pointwise", index, n))
    return dict(sign=int(actual * jac / raw), density=str(actual * jac), radicand=str(full))


@cache
def integrate(key, flags):
    ring = fmpq_mpoly_ctx.get(("x", "s", "y", "t", "m", "n", "r", "v", "c", "d"))
    x, s, y, t, m, n, r, v, c, d = ring.gens()
    z = x * (m - n)
    w = s + x * n
    f = y * c * (r - v)
    g = y * (d * (r - v) - v) - t
    i, j, k = key
    check(j >= 1, "uncancelled pole")
    poly = c**2 * (m - n) * (r - v) * z**i * f ** (j - 1) * (z * g - w * f) ** k
    out = Counter()
    for powers, coef in poly.terms():
        value = -coef / 8
        for h, split in enumerate(flags):
            a, b = map(int, powers[2 * h : 2 * h + 2])
            e, l = map(int, powers[4 + 2 * h : 6 + 2 * h])
            value *= fac(b) * gamma(2 * a + 3) / gamma(2 * a + 2 * b + 7)
            value *= Q(-1 if split else 3, 8 * (l + 1) * (e + 1 if split else e + l + 2))
        out[tuple(map(int, powers[8:]))] += value
    return {k: v for k, v in out.items() if v}


def margins(edges, powers):
    vertices = sorted(set(sum(edges, ())))
    B = [[int(i == a) - int(i == b) for i in vertices[1:]] for a, b in edges]
    margin = 52
    for n in range(1, 9):
        for subset in combinations(range(9), n):
            h = n - Matrix([B[i] for i in subset]).rank()
            margin = min(margin, min(sum(p[i] for i in subset) for p in powers) - 13 * h)
    return margin


def audit(base, block):
    edges = tuple(map(tuple, block["edges"]))
    group = maps(edges)
    formula = build(base, chart=geometry)
    labels = tuple(map(tuple, block["basis"]))
    raw = {
        tuple(2 * int(x) + (5 if i < 2 else 2) for i, x in enumerate(p))
        for f in formula[2].values()
        for p in f.monoms()
    }
    before = margins(edges, raw)
    check(
        all(sum(p) == 52 for p in raw)
        and len(raw) == block["raw_powers"]
        and before == block["raw_twice_min_margin"] > 0,
        "raw margins",
    )
    check(all(sum(a) == 52 for a, *_ in block["rows"]), "homogeneity")
    details = {}
    colors = defaultdict(Counter)
    for index in range(base, base + 3):
        flags = shape(index, edges)
        charts = [
            original_test(index, edges, formula, flags, n, data) for n, data in enumerate(samples())
        ]
        (sign,) = {row["sign"] for row in charts}
        check(charts[:3] == block["corner_tests"][str(index)], (index, charts))
        layout = tuple((a, b, c, d) for (a, d), (b, c) in zip(edges, ((0, 9), (4, 5))))
        basis = signs(index, layout, geometry(index))
        check(
            sign == -prod(basis) and list(basis) == block["orientations"][index - base],
            "chart and cycle signs",
        )
        out = defaultdict(Counter)
        for key, poly in formula[2].items():
            coeffs = integrate(key, flags)
            check(set(coeffs) <= set(labels), key)
            for powers, c in poly.terms():
                p = tuple(int(v) * 2 + (5 if i < 2 else 2) for i, v in enumerate(powers))
                canon = min(tuple(p[j] for j in sigma) for sigma in group)
                for pair, w in coeffs.items():
                    out[canon][pair] += sign * int(c) * w
        data = {a: row for a, row in out.items() if any(row.values())}
        colors_map = trace(index, labels)
        for powers, row in data.items():
            for (i, j), value in row.items():
                for h in range(4):
                    colors[powers][h] += value * colors_map[i, j, h]
        for row in block["rows"]:
            expect = [str(data.get(tuple(row[0]), Counter())[pair]) for pair in labels]
            check(expect == row[1 + index - base], ("moment", index, row, expect))
        check(len(data) == block["powers_per_graph"][index - base], index)
        details[str(index)] = dict(
            orientation=basis, sign=sign, flags=flags, powers=len(data), fresh=charts[-1]
        )
        print(index, sign, len(data), file=sys.stderr, flush=True)
    check(len(colors) == len(block["rows"]), "orbit count")
    for row in block["rows"]:
        value = colors[tuple(row[0])]
        check(row[-1] == [str(value[i]) for i in range(4)], ("detector", row))
    margin = margins(edges, colors)
    check(margin == block["twice_min_margin"] > 0, "faces")
    return dict(
        checked=details,
        orbits=len(colors),
        raw_powers=len(raw),
        raw_margin=before,
        margin=margin,
        **certify(block, base, formula[0])
    )


if __name__ == "__main__":
    archive = json.loads((TARGET / "two.json").read_text())
    result = {k: audit(int(k), v) for k, v in archive.items()}
    check(set(archive) == {"59", "286", "383"}, "bases")
    total = Q(sum(row["lower_bound_over_10_to_10"] for row in result.values()), 10**10)
    check(total > Q(1, 15000), "combined detector")
    print(json.dumps(dict(groups=result, lower_bound=str(total)), indent=2))
