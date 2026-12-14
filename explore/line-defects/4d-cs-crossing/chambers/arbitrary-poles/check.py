"""All monomial sectors at selected arbitrary Wilson pole powers."""

from pathlib import Path
from itertools import combinations
from math import prod
from hashlib import sha256
import json
import sympy as S

HERE = Path(__file__).resolve().parent


def cotrees(edges, kind):
    """Separate all spokes, pair only the 0 spokes, or join all spokes."""
    G = []
    for i, (a, b) in enumerate(edges):
        if a < 2:
            if kind == 0 or (kind == 1 and a == 1):
                a = -1 - i
            else:
                a = 0
        G.append((a, b))
    vertices = {u for e in G for u in e}
    out = []
    for subset in combinations(range(len(G)), len(vertices) - 1):
        rel = {x: x for x in vertices}
        for j in subset:
            a, b = G[j]
            c = rel[a]
            rel = {x: rel[b] if rel[x] == c else rel[x] for x in rel}
        if len(set(rel.values())) == 1:
            out.append(sum(1 << i for i in range(len(G)) if i not in subset))
    return out


def degrees(bases, n):
    return [max((a & t).bit_count() for a in bases) for t in range(1 << n)]


def census(rows, n, p, r, m):
    """Degree constraints at infinity, by strict subset inequalities."""
    X, H, Y = rows
    mask = (1 << n) - 1
    d = (
        lambda b: 2 * p * X[b]
        + (2 * r + 1) * H[b]
        + (2 * m + 3) * Y[b]
        - 2 * b.bit_count()
    )
    assert d(mask) % 2 == 0
    total = d(mask) // 2
    cap = [(d(t) - 1) // 2 for t in range(mask)]
    if total < 0 or min(cap[1:]) < 0:
        return 0, None
    # Keep all lower and upper bounds on each prefix. Upper bounds implied
    # by a disjoint partition of that mask need no new test.
    lists = [[] for j in range(n)]
    for t in range(1, mask):
        h = (t - 1) & t
        while h:
            if cap[h] + cap[t ^ h] <= cap[t]:
                break
            h = (h - 1) & t
        if not h:
            lists[t.bit_length() - 1].append(
                (tuple(i for i in range(t.bit_length() - 1) if t >> i & 1), cap[t])
            )
    for lst in lists:
        lst.sort(key=lambda a: len(a[0]))
    digest = sha256()

    def visit(alpha, left):
        j = len(alpha)
        last = left
        first = max(0, left - cap[mask ^ ((1 << (j + 1)) - 1)]) if j < n - 1 else left
        for rest, top in lists[j]:
            last = min(last, top - sum(alpha[i] for i in rest))
            if last < first:
                return 0
        if j + 1 == n:
            if last < left:
                return 0
            digest.update(bytes(alpha + (left,)))
            return 1
        return sum(visit(alpha + (i,), left - i) for i in range(first, last + 1))

    c = visit((), total)
    return c, digest.hexdigest() if c else None


def double_pair(bases):
    a, b, c, d, e, f, g, h = S.symbols("a b c d e f g h")

    def polynomial(row):
        return sum(
            prod(t for j, t in enumerate((a, b, c, d, e, f, g, h)) if subset >> j & 1)
            for subset in row
        )

    X, H, Y = map(polynomial, bases)
    core = (c + d) * X + f * (g + h)
    T = c * d * X + c * h * (f + g) + d * g * (f + h) + f * g * h
    assert X == f + g + h and not S.expand(H - (a + b) * X)
    assert not S.expand(Y - (a + b) * (T + e * core) - a * b * core)
    A, B, C, p, q, y, z, k = S.symbols("A B C p q y z k")
    R = A * B + B * C + C * A
    subs = {f: R / C, g: R / B, h: R / A, c: p - A, d: q - B}
    assert not S.cancel((core / X).subs(subs) - p - q)
    assert not S.cancel((T / X).subs(subs) - p * q - C * (p + q))
    assert not S.cancel((f / X**3).subs(subs) * R**3 / (A * B * C) ** 2 - A * B / R**2)

    # Affine factors at each stage.
    def pairs(row):
        return [x - y for x, y in combinations(map(S.sympify, row), 2)]

    def clean(expr, symbol, roots):
        for f in S.cancel(expr).as_numer_denom():
            if not f:
                continue
            for u in roots:
                while not S.cancel(f.subs(symbol, u)):
                    f = S.cancel(f / (symbol - u))
            assert not f.has(symbol), (expr, f)

    bset = [0, q, -C, -p * C / (p + C)]
    for t in pairs([0, p, -B * C / (B + C)]) + [B + C]:
        clean(t, B, bset)
    for t in pairs(bset) + [p + C]:
        clean(t, C, [0, -p, -q, -p * q / (p + q)])
    yset = [0, 1, -1, S.I * k, -S.I * k, S.I / k, -S.I / k]
    T0 = 1 / (1 + k**2)
    S0 = k**2 * T0
    C0 = S0 * T0 * (1 / y**2 - 1)
    for t in [C0, C0 + S0, C0 + T0, C0 + S0 * T0]:
        clean(t, y, yset)
    for t in pairs(yset) + [S0, T0, S0 - T0]:
        clean(t, k, [0, 1, -1, S.I, -S.I])
    return len(bases[-1])


def example():
    a, b, p, t, z, x, y = S.symbols("a b p t z x y")
    R = p * (1 - p) * (a * b + z * (a * p + b * (1 - p)))
    K = p * (1 + z / b) + (1 - p) * (1 + z / a)
    assert not S.cancel((p * (1 - p)) ** 2 * a * b / R**2 - 1 / (a * b * K**2))
    l, m, u = S.symbols("l m u")
    # Integral over p by p=t^2/(1+t^2), l,m are the positive square roots.
    rational = 2 * t**2 / ((1 + t**2) * (m * m + l * l * t * t) ** 2)
    pieces = S.apart(rational, t)
    A = pieces.coeff(1 / (1 + t**2))
    B = pieces.coeff(1 / (m * m + l * l * t * t))
    C = pieces.coeff(1 / (m * m + l * l * t * t) ** 2)
    assert not S.cancel(
        rational
        - A / (1 + t**2)
        - B / (m * m + l * l * t * t)
        - C / (m * m + l * l * t * t) ** 2
    )
    assert not S.cancel(
        A / 2 + B / (2 * l * m) + C / (4 * l * m**3) - 1 / (2 * l * m * (l + m) ** 2)
    )
    # x=1/l, y=1/m
    scaled = 1 / (l * m * (l + m) ** 2 * (l * l - 1) * (m * m - 1))
    assert not S.cancel(
        scaled.subs({l: 1 / x, m: 1 / y}) * 4 / (x**3 * y**3)
        - 4 * x**2 * y**2 / ((1 - x * x) * (1 - y * y) * (x + y) ** 2)
    )
    body = x**2 * t**2 / ((1 + x) * (1 + t) ** 2 * (1 - t * t * x * x))
    A = t**2 / ((1 - t) * (1 + t) ** 3)
    B = -1 / (2 * (1 + t) ** 3)
    C = -1 / (2 * (1 - t) * (1 + t) ** 2)
    assert not S.cancel(body - A / (1 + x) + B * t / (1 - t * x) - C * t / (1 + t * x))
    l0, l1, l2 = S.symbols("log2 logt log1")
    z0 = (
        (A * l0 + B * (l0 + l1 - l2) + C * (l0 - l2)).subs(t, (1 - t) / (1 + t))
        * 2
        / (1 + t) ** 2
    )
    assert not S.cancel(8 * z0 + 4 * l0 + (1 + t) * l1 - (1 + t) ** 2 / t * l2)
    value = (
        (32 * S.pi / 3)
        * (-4 * l0 + S.Rational(5, 4) + S.pi**2 / 12 + 4 * l0 - 2 + S.Rational(1, 4))
        / 8
    )
    assert not S.expand(value - S.pi * (S.pi**2 - 6) / 9)
    return str(S.factor(value))


def check():
    edges = json.loads((HERE.parent / "resistance.json").read_text())
    cases = [(0, 0, 1), (1, 0, 1), (1, 0, 2), (1, 0, 3), (2, 1, 1), (0, 2, 2)]
    result = []
    for index, g in enumerate(edges):
        n = len(g["edges"])
        bases = [cotrees(g["edges"], i) for i in range(3)]
        if index == 0:
            double_pair(bases)
        rows = [degrees(f, n) for f in bases]
        counts = [census(rows, n, *v) for v in cases]
        result.append(
            dict(
                graph=index,
                monomials=[w for w, _ in counts],
                sha256=[w for _, w in counts],
            )
        )
    return dict(graph_zero=example(), powers=cases, results=result)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
