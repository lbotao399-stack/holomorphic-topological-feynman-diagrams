"""Independent single-arm density, scalar and colour checks. Run with Python 3 and python-flint."""

from collections import Counter
from functools import cache
from itertools import combinations, product, permutations
from fractions import Fraction as F
from math import prod, comb, factorial as fac
from pathlib import Path
import json, sys
from flint import fmpq as Q, fmpq_mat as Matrix

ROOT = Path(__file__).resolve().parents[2]
ORDER = ROOT / "explore/five-d-cs-costello/order-six"
TARGET = ORDER / "six-core"
GRAPHS = json.loads((ORDER / "census/graphs_10.json").read_text())


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def orientation(index):
    edges = tuple((x, y) for path in GRAPHS[index]["chains"] for x, y in zip(path, path[1:]))
    B = [[int(v == a) - int(v == b) for v in range(13)] for a, b in edges]
    tree = []
    for j in range(19):
        if Matrix([B[k] for k in tree + [j]]).rank() > len(tree):
            tree.append(j)
    chords = [k for k in range(19) if k not in tree]
    inv = Matrix([B[j] for j in tree]).inv()
    m = -Matrix([B[j] for j in chords]) * inv
    C = [
        [int(k == j) if k in chords else int(m[i, tree.index(k)]) for k in range(19)]
        for i, j in enumerate(chords)
    ]
    vol = Matrix(Matrix(B).transpose().tolist() + C).det()
    if vol < 0:
        C[0] = [-x for x in C[0]]
    check(Matrix(C) * Matrix(B) == Matrix(6, 13) and vol, "Cycle matrix")
    return edges, Matrix(B), Matrix(C), int(abs(vol))


def density(index, t, p, omit=0):
    """Expand six-form Pfaffian by all pairings and complementary holomorphic minors."""
    edges, B, C, count = orientation(index)
    weights = Matrix([[c / Q(r) for c in row] for r, row in zip(t, B.tolist())])
    flow = weights * (B.transpose() * weights).inv() * Matrix([[0, 0]] * 10 + [list(x) for x in p[:3]])
    H = Matrix([[x * w for x, w in zip(row, t)] for row in C.tolist()]) * C.transpose()
    U = H.det()
    check(U == (B.transpose() * weights).det() * prod(t), "Metric identity")
    W = (C.transpose() * H.inv() * C).tolist()
    kept = [j for j in range(19) if j != omit]
    cols = [tuple(int(x) for x in row) for row in C.transpose().tolist()]
    psi = [[x * flow[j, a] for a in range(2) for x in cols[j]] for j in range(19)]

    @cache
    def haf(i, j, k, l):
        return W[i][j] * W[k][l] + W[i][k] * W[j][l] + W[i][l] * W[j][k]

    def minor(sub):
        return int(Matrix([cols[j] for j in sub]).det())

    value = Q(0)
    matches = terms = 0
    for sub in combinations(kept, 6):
        delta = minor(sub)
        if not delta:
            continue
        matches += 1
        alt = Matrix([psi[j] for j in kept if j not in sub]).det()
        if not alt:
            continue
        terms += 1
        sign = (-1) ** (sum(sub) - sum(j > omit for j in sub) - 15)
        f = sum(W[sub[0]][j] * haf(*(k for k in sub[1:] if k != j)) for j in sub[1:])
        value += sign * delta * f * alt
    check(matches > 0 and terms <= count, "spanning trees")
    return (-1) ** (omit + 1) * value / (8 * t[omit] * U**2), U


def chart(index, term, p):
    times, arm, tails, sources = p
    chains = GRAPHS[index]["chains"]
    edges = [(x, y) for path in chains for x, y in zip(path, path[1:])]
    total = {frozenset(e): Q(t) for e, t in zip(term, times)}
    jac = Q(1)
    metric = Q(1)
    for loc, (xx, ss, uu) in zip(((2, 8, 1, 7), (8, 0, 9, 1)), arm):
        a, b, c, d = loc
        x, s, u = map(lambda y: Q(str(y)), (xx, ss, uu))
        R = total.pop(frozenset((a, d)))
        total[frozenset((a, b))] = R * (1 - x - s)
        total[frozenset((c, d))] = R * s
        first = x * R / u
        second = x * R / (1 - u)
        jac *= R**2 * first * second / (u * (1 - u) * x * R)
        metric *= first + second
        if a == 2:
            total[frozenset((b, c))] = second
            outer = first
    segments = {}
    for path in chains:
        a, b = path[0], path[-1]
        if (a, b) == (0, 9):
            R = first
            first = second
        elif (a, b) == (1, 8):
            R = outer
        else:
            R = total.pop(frozenset((a, b)))
        z = [1] + [Q(str(tails[j - 10])) for j in path[1:-1]] + [0]
        for i, (a, b) in enumerate(zip(path, path[1:])):
            segments[a, b] = R * (z[i] - z[i + 1])
        jac *= R ** (len(z) - 2)
    check(not total and len(segments) == 19 and min(segments.values()) > 0, "Chart")
    return [segments[e] for e in edges], jac, metric


def permutation(edges):
    vertices = sorted(set(sum(edges, ())))
    slots = {frozenset(edge): i for i, edge in enumerate(edges)}
    triangles = [
        s for s in combinations(vertices, 3) if all(frozenset(e) in slots for e in combinations(s, 2))
    ]
    if triangles:
        first, other = triangles
        second = tuple(next(v for v in other if frozenset((u, v)) in slots) for u in first)
        order = list(combinations(first, 2)) + list(combinations(second, 2)) + list(zip(first, second))
        family = "prism"
    else:
        left = [v for v in vertices if frozenset((v, vertices[0])) in slots]
        order = list(product(left, sorted(set(vertices) - set(left))))
        family = "K33"
    perm = tuple(slots[frozenset(e)] for e in order)
    check(sorted(perm) == list(range(9)), edges)
    return family, perm


@cache
def arm(key, split, joined):
    """Expand offsets as polynomials before applying the triangle and square moments."""
    from flint import fmpq_mpoly_ctx

    ring = fmpq_mpoly_ctx.get(("x", "s", "y", "t", "m", "n", "r", "v", "c", "d"))
    x, s, y, t, m, n, r, v, c, d = ring.gens()
    z = x * y * (m - n)
    w = s + x * (t + y * n)
    if joined:
        f = c * (r - v)
        g = d * (r - v) - v
        a, b, k = key
        poly = (m - n) * c * z**a * f**b * (z * g - w * f) ** k
    else:
        a, b, k, g, h = key
        poly = (m - n) * z**a * c**b * (z * d - w * c) ** k * r**g * v**h
    result = Counter()
    for powers, coef in poly.terms():
        i, j, a, b, e, f, g, h, k, l = map(int, powers)
        value = Q(-1 if split else 3, 160) * coef
        value *= (
            Q(fac(i) * fac(j), fac(i + j + 2)) * fac(b) * gamma(2 * a + 3) / gamma(2 * a + 2 * b + 7)
        )
        value /= (f + 1) * (e + 1 if split else e + f + 2) * (h + 1) * (g + h + 2 if joined else g + 1)
        result[k, l] += value
    return result


def scalar_terms(formula, edges, extra):
    U, q, polys = formula
    d = 2 * q + 1
    family, perm = permutation(tuple(map(tuple, edges)))
    cache = {}
    out = {}
    for key, poly in polys.items():
        value = [Q(0), Q(0)]
        for p, coef in poly.terms():
            alpha = tuple(int(p[j]) + 1 + extra[j] for j in perm)
            if alpha not in cache:
                cache[alpha] = mapped(family, alpha, d)
            for h, c in enumerate(cache[alpha]):
                value[h] += int(coef) * c
        out[key] = value
    return out, len(cache), sum(map(len, polys.values()))


def verify_terms(base, index, split, table, sums, sign, joined=True):
    result = Counter()
    for label, period in sums.items():
        for key, value in arm(label, split, joined).items():
            for h, c in enumerate(period):
                result[key + (h,)] += sign * c * value
    record = table[str(index)]
    expect = {(i, j, h): Q(v) for i, j, a, b in record["polynomial"] for h, v in enumerate((a, b))}
    check(
        {k: v for k, v in result.items() if v} == {k: v for k, v in expect.items() if v},
        (base, index, result, expect),
    )
    source = ((1, 0), (0, 1), (1, 1), (-2, -2))

    def wedge(x, y):
        return x[0] * y[1] - x[1] * y[0]

    for p in permutations(range(4)):
        x, y, a, b = [source[i] for i in p]
        B = wedge(x, y)
        C = wedge(b, a)
        D = wedge(x, a)
        val = [Q(0), Q(0)]
        for (i, j, h), c in result.items():
            if c:
                val[h] += c * B ** (6 - i - j) * C**i * D**j
        check([str(z) for z in val] == record["values"]["".join(map(str, p))], (index, p))
    return sorted((i, j, h, str(x)) for (i, j, h), x in result.items() if x)


@cache
def gamma(n):
    """Rational part of Gamma(n/2), after removing sqrt(pi) at odd n."""
    if n <= 0:
        raise ArithmeticError(n)
    return Q(fac(n // 2 - 1)) if not n % 2 else Q(fac(n - 1), 4 ** (n // 2) * fac(n // 2))


@cache
def gauss(n):
    """n=2*nu, rational coefficients for a^i v^j exp(-av)*sqrt(pi)."""
    if n == 1:
        return {(-1, 0): Q(1)}
    if n < 0:
        return {(i - n, j + n): 2 ** (-n) * c for (i, j), c in gauss(-n).items()}
    out = Counter()
    for (i, j), value in gauss(n - 2).items():
        out[i - 2, j] -= value * i / 2
        out[i - 1, j + 1] += value / 2
    return out


@cache
def star(beta, d):
    """Doubled position powers beta and spatial dimension d."""
    n = sum(beta)
    if not d < n or max(beta) >= d or min(beta) <= 0:
        raise ArithmeticError(beta)
    b = 2 * d - n
    r = max(0, (1 - b) // 2)
    b += 2 * r
    out = Counter()
    for i in range(r + 1):
        for j in range(r + 1 - i):
            k = r - i - j
            weight = comb(r, i) * comb(r - i, j)
            nu = tuple(n - d - x - 2 * t for x, t in zip(beta, (i, j, k)))
            if not b:
                out[tuple(-x for x in nu)] += weight * prod(map(gamma, nu))
                continue
            weight *= Q(2) ** (1 - b) / gamma(b)
            for term in product(*(gauss(x).items() for x in nu)):
                order = b + sum(e[1] for e, _ in term)
                if order <= 0:
                    raise ArithmeticError((n, d, b, nu, order))
                key = tuple(e[0] for e, c in term)
                assert sum(key) - order == d - n
                out[key] += weight * prod(c for e, c in term) * fac(order - 1) / 2**order
    assert out and min(out.values()) > 0
    return out


@cache
def harmonic(n):
    return sum((Q(1, j) for j in range(1, n + 1)), Q(0))


def primitive(n, log):
    """Constant coefficient at the lower cut for an optional log(1-x) multiplier."""
    if n == -1:
        return Q(0), Q(-1, 6) if log else Q(0)
    if not log:
        return Q(1, n + 1), Q(0)
    if n >= 0:
        return -harmonic(n + 1) / (n + 1), Q(0)
    k = -1 - n
    return harmonic(k - 1) / k - Q(1, k * k), Q(0)


@cache
def weighted(a, j, log):
    assert j >= 0
    x, y = Q(0), Q(0)
    for i in range(j + 1):
        w = (-1) ** i * comb(j, i)
        r, s = primitive(a + i, log)
        x += w * r
        y += w * s
    return x, y


@cache
def box(a, b, p, r, h):
    # x^a (1-x)^p, times integral over 0<v<x of v^r (x-v)^h (1-v)^b.
    u, w = Q(0), Q(0)
    for i in range(h + 1):
        for j in range(r + 1):
            c = (-1) ** (i + j) * comb(h, i) * comb(r, j)
            k = b + h - i + j + 1
            if k:
                u += Q(c, k) * (weighted(a, p + i, False)[0] - weighted(a, p + i + k, False)[0])
            else:
                x, y = weighted(a, p + i, True)
                u -= c * x
                w -= c * y
    return u, w


@cache
def triangle(a, b, c, h):
    assert a <= b <= c and min(a, b, c) >= -2 * h - 1
    if c < 0:
        out = []
        for i in range(3):
            key = [a, b, c]
            key[i] += 1
            out.append(triangle(*sorted(key), h))
        return tuple(sum(row) / 2 for row in zip(*out))
    x, y = Q(0), Q(0)
    for i in range(c + 1):
        r, s = box(a, b, h + i, h + c - i, h)
        x += comb(c, i) * r
        y += comb(c, i) * s
    return x, y


def period(positions, direct, d):
    h = (d - 3) // 2
    poly = {tuple(1 - x for x in direct): prod(gamma(x) for x in direct if x)}
    for beta in positions:
        vals = star(beta, d)
        new = Counter()
        for (a, b, c), x in poly.items():
            for (u, v, w), t in vals.items():
                new[a + u, b + v, c + w] += x * t
        poly = new
    x, y = Q(0), Q(0)
    for key, w in poly.items():
        a, b = triangle(*sorted(key), h)
        x += w * a
        y += w * b
    scale = 2 ** (2 + 2 * h) / (gamma(d) * gamma(d - 1))
    return x * scale, y * scale


def mapped(name, alpha, d):
    if sum(alpha) != 2 * d or min(alpha) <= 0 or 2 * max(alpha) >= d:
        raise ValueError(alpha)
    if name == "prism":
        # dual terminal labels I01,I02,I12. Opposite edges are rungs 2,1,0.
        return period(
            [tuple(2 * x for x in alpha[:3]), tuple(2 * x for x in alpha[3:6])],
            tuple(2 * x for x in alpha[:5:-1]),
            d,
        )
    if name != "K33":
        raise ValueError(name)
    return period([tuple(d - 2 * x for x in row) for row in zip(*[iter(alpha)] * 3)], (0, 0, 0), d)


sys.path.insert(0, str(TARGET))


def samples():
    from single_chart import examples

    yield from examples()
    yield (
        (1, 4, 5, 3, 7, 2, 9, 6, 8),
        ((F(2, 9), F(5, 9), F(1, 5)), (F(2, 5), F(1, 5), F(2, 3))),
        (F(2, 3), F(1, 4), F(5, 6), F(1, 5)),
        ((3, 1), (-1, 2), (-2, -4), (0, 1)),
    )


def points(i):
    tails = [p for p in GRAPHS[i]["chains"] if p[0] in range(2, 8) and p[-1] in range(2, 8)]
    ordered = sorted(tails, key=lambda p: (p[1] if len(p) > 2 else 99, p[0], p[-1]))
    edges = [(2, 7)] + [(p[0], p[-1]) for p in ordered]
    out = []
    for n, data in enumerate(samples()):
        t, vol, metric = chart(i, edges, data)
        coeff, U = density(i, t, data[-1], omit=3 * n + 2)
        out.append(dict(density=str(coeff * vol), radicand=str(U), core_det=str(U / metric)))
    return {"edges": list(map(list, edges)), "rows": out}


def signs(index, layout, core):
    """Differentiate all original segment lengths in radial-first order."""
    edges, chords = core[:2]
    T, arms, tails, p = list(samples())[-1]
    variables = [Q(str(t)) for t in (*T, *arms[0], *arms[1], *tails)]
    paths = GRAPHS[index]["chains"]
    segments, B, C, _ = orientation(index)
    selected = []
    for a, b, c, d in layout:
        direct = next(h for h in paths if {h[0], h[-1]} == {b, c})
        selected.append((b, direct[1] if direct[0] == b else direct[-2]))
    for j in chords:
        a, b = edges[j]
        if j < len(layout) and (a, b) == (layout[j][0], layout[j][-1]):
            selected.append((a, layout[j][1]))
        else:
            (path,) = [h for h in paths if (h[0], h[-1]) == (a, b)]
            selected.append((a, path[1]))
    lines = []
    for i, j in selected:
        flip = (i, j) not in segments
        idx = segments.index((j, i) if flip else (i, j))
        lines.append([(-1) ** flip * C[r, idx] for r in range(6)])
    basis = Matrix(lines).det()
    # Each variable has one unit derivative in turn.
    gradients = []
    for column in range(19):
        values = [(x, int(i == column)) for i, x in enumerate(variables)]
        times = {frozenset(e): [q] for e, q in zip(edges, values)}
        volume = Q(1)
        for layer, (a, b, c, d) in enumerate(layout):
            (x, dx), (s, ds), (u, du) = values[9 + 3 * layer : 12 + 3 * layer]
            R, dR = times[frozenset((a, d))].pop()
            times[frozenset((a, b))] = [(R * (1 - x - s), dR * (1 - x - s) - R * (dx + ds))]
            times[frozenset((c, d))] = [(R * s, dR * s + R * ds)]
            L, dL = x * R, x * dR + dx * R
            times[frozenset((b, c))] = [
                (L / l, (dL * l - L * dl) / (l * l)) for l, dl in ((1 - u, -du), (u, du))
            ]
            if layer == 0 and layout[1][0] == b:
                times[frozenset((b, c))].reverse()
            volume *= x * R**3 / (u * (1 - u)) ** 2
        row = []
        lengths = []
        for path in paths:
            R, dR = times[frozenset((path[0], path[-1]))].pop()
            grid = [(1, 0)] + [values[j + 5] for j in path[1:-1]] + [(0, 0)]
            for (a, da), (b, db) in zip(grid, grid[1:]):
                lengths.append(R * (a - b))
                row.append(dR * (a - b) + R * (da - db))
            volume *= R ** (len(path) - 2)
        gradients.append(row)
    chart = Matrix([lengths] + gradients[1:]).det()
    check(abs(chart) == volume and abs(basis) == 1, "volume or orientation")
    return int(chart / volume), int(basis)


COLORS = json.loads((ORDER / "census/six_loop_colors.json").read_text())
SOURCE = ((1, 0), (0, 1), (1, 1), (-2, -2))


def trace(index, labels):
    tensor = COLORS[index]
    check(index == tensor["graph"], "Color census")
    units = [
        Matrix([[int(i == u and j == (u + 1) % 4) for j in range(4)] for i in range(4)])
        for u in range(4)
    ]

    def wedge(x, y):
        return x[0] * y[1] - x[1] * y[0]

    matrix = Counter()
    for perm in permutations(range(4)):
        factors = Counter()
        sign = (-1) ** sum(a > b for a, b in combinations(perm, 2))
        for term in tensor["bare"]:
            tr = Q(sign, GRAPHS[index]["aut"])
            for word in term["trace"]:
                T = prod(
                    (units[perm[j]] for j in word),
                    start=Matrix([[int(i == j) for i in range(4)] for j in range(4)]),
                )
                tr *= sum(T[i, i] for i in range(4))
            for degree, v in term["rank_coefficients"]:
                if tr:
                    check(degree in (0, 2, 4, 6), "Degree")
                    factors[degree // 2] += v * tr
        x, y, a, b = [SOURCE[i] for i in perm]
        for i, j in labels:
            value = wedge(x, y) ** (6 - i - j) * wedge(b, a) ** i * wedge(x, a) ** j
            for k, z in factors.items():
                matrix[i, j, k] += z * value
    return matrix


def single_sign(i, points, formula, joined, split):
    U, q, poly = formula
    signs = set()
    for n, (T, params, tails, p) in enumerate(samples()):
        (x, h, u), (y, s, v) = [[Q(str(w)) for w in a] for a in params]
        m, l, r, t = [Q(str(w)) for w in tails]

        def wedge(x, y):
            return x[0] * y[1] - x[1] * y[0]

        B = wedge(p[0], p[1])
        c, d = Q(wedge(p[3], p[2]), B), Q(wedge(p[0], p[2]), B)
        z, w = x * y * (m - l), h + x * (s + y * l)
        f, g = (c * (r - t), d * (r - t) - t) if joined else (c, d)

        def term(key):
            a, b, k = key[:3]
            i, j = (0, 0) if joined else key[3:]
            return z**a * f**b * (z * g - w * f) ** k * r**i * t**j

        value = sum(int(P(*T)) * term(key) for key, P in poly.items())
        core = int(U(*T))
        row = points["rows"][n]
        check(str(core) == row["core_det"], ("core", i, n))
        scale = Q(row["radicand"]) / core * (1 - u) * u * u * y * (-v * (1 - v) if split else v * v)
        scale *= B**6 * (m - l) ** 2 * T[1] * (T[1] * c if joined else T[2])
        raw = scale * value / (8 * z * core**q)
        actual = Q(row["density"])
        check(abs(raw) == abs(actual), ("grounded", i, n, raw, actual))
        if actual:
            signs.add(int(actual / raw))
    (sign,) = signs
    return sign


def controls():
    C = ROOT / "explore/circuit-general"
    out = {}
    for n in ("prism", "K33"):
        for q in (7, 9, 11):
            path = C / f"topological-completion/tables/{n}_q{q}o2.json"
            if not path.exists():
                path = C / f"cores/tables/{n}_q{q}o2.json"
            vals = json.loads(path.read_text())["values"]
            for a, entry in vals:
                x, y = mapped(n, a, q)
                check(x == Q(entry.get("sqrtpi^4", "0")) and y == Q(entry.get("sqrtpi^8", "0")), (n, a))
            out[path.name] = len(vals)
    return out


def single():
    import single_base as same
    import single_mixed_base as mixed

    result = {}
    combined = Counter()
    for module, name in ((same, "single"), (mixed, "single_mixed")):
        table = json.loads((TARGET / (name + ".json")).read_text())
        joined = module is same
        extra = (1, 2, 0, 0, 0, 0, 0, 0, 0) if joined else (1, 1, 1, 0, 0, 0, 0, 0, 0)
        for i, j in module.SPLIT.items():
            formula = module.build(i)
            sums, unique, total = scalar_terms(formula, table[str(i)]["edges"], extra)
            for k in (i, j):
                row = table[str(k)]
                data = points(k)
                check(
                    row["edges"] == data["edges"]
                    and row["terms"] == total
                    and row["scalar_powers"] == unique,
                    k,
                )
                direct, other = [p for p in GRAPHS[k]["chains"] if (p[0], p[-1]) == (0, 9)]
                split = len(direct) == 3
                check(len(direct) + len(other) == 6 and split == (k == j), "arm type")
                sign = single_sign(k, data, formula, joined, split)
                out = verify_terms(i, k, split, table, sums, sign, joined)
                matrix = trace(k, set((a, b) for a, b, h, c in out))
                for a, b, h, c in out:
                    for power in range(4):
                        combined[power, h] += matrix[a, b, power] * Q(c)
                chart_sign, basis = signs(k, ((2, 8, 1, 7), (8, 0, 9, 1)), module.geometry(k))
                check(sign == chart_sign * basis * (1 if joined else -1), ("sign", k))
                for n, expected in enumerate(row["grounded"]):
                    actual = data["rows"][n]
                    check(
                        expected
                        == dict(density=actual["density"], radicand=actual["radicand"], sign=sign),
                        k,
                    )
                result[k] = dict(
                    orientation=(chart_sign, basis),
                    sign=sign,
                    terms=total,
                    unique=unique,
                    coefficients=len(out),
                    fresh=data["rows"][-1],
                )
                print(k, sign, total, unique, len(out), file=sys.stderr, flush=True)
    check(set(result) == set(range(11, 55)), "coverage")
    channels = {str(2 * i): [str(combined[i, h]) for h in range(2)] for i in range(4)}
    target = json.loads((TARGET / "assembly.json").read_text())
    check(channels == target["single_before_divisor"], "raw color sum")
    return dict(controls=controls(), channels=channels, graphs=dict(sorted(result.items())))


if __name__ == "__main__":
    print(json.dumps(single(), indent=2))
