"""Exterior characters and full last-ratio transfer on marked core 3."""

from itertools import combinations
import json
from pathlib import Path
import sympy as s

a, b, v = s.symbols("a b v")
E = a * b + a + b


def check(x):
    assert s.factor(s.together(x)) == 0


def character(expr):
    n, d = s.fraction(s.cancel(expr))
    assert n != 0
    return frozenset(
        s.factor(p) for p, e in s.factor_list(n * d, a, b)[1] if e % 2 and p.has(b)
    )


def display(L):
    return sorted(s.sstr(s.prod(m)) for m in L)


def exterior(D, C, u, root):
    w = s.symbols("w")
    R = u * v + (u + v) * w
    K = D + v + v * w / u
    N = u * D + v * D + u * v
    check(N - v * (D - w) - u * K)
    # Only the following v factors come from elimination of w.
    div = {v, D + v, u + v, N}
    poles = [0, D, -u * v / (u + v), -u * (D + v) / v]
    actual = set()
    for p, q in combinations(poles, 2):
        n, d = s.fraction(s.cancel(p - q))
        actual.update(
            s.monic(poly, v) for poly, t in s.factor_list(n * d)[1] if poly.has(v)
        )
    assert actual <= {s.monic(poly, v) for poly in div}
    S = 1 if root == 2 else C - v
    subs = [(0, D * u * v), (-u * (D + v) / v, -u * (N / v) ** 2), (s.oo, -u - v)]
    angle = [(0, u**2 * v**2 * (D + v)), (D, v * N**2), (s.oo, v**2 * (u + v))]
    classes = set()
    for P, items in [(R * (D - w), subs), (u * v * R * K, angle)]:
        for p, x in items:
            check((s.expand(P).coeff(w, 2) if p == s.oo else P.subs(w, p)) - x)
            n, d = s.fraction(s.cancel(S * x))
            f = s.prod(t for t, m in s.factor_list(n * d, v)[1] if m % 2)
            f *= s.factor_list(n * d, v)[0]
            for q in [0, C, -u, -D, -u * D / (u + D), s.oo]:
                if q == s.oo:
                    if s.degree(f, v) % 2:
                        continue
                    g = s.LC(f, v)
                else:
                    g = s.factor(f.subs(v, q))
                    if g == 0:
                        continue
                classes.add(character(g))
    return classes


def all_subsets(gens):
    return {
        character(s.prod(c))
        for j in range(len(gens) + 1)
        for c in combinations(gens, j)
    }


def table():
    info = json.loads(Path(__file__).with_name("ten5.json").read_text())["graph"]
    counts = {}
    for _, (ct, e, _) in info["marks"].items():
        counts[e] = counts.get(e, 0) + ct
    # (D,C,u) are scaled conductances, equivalently arms at 1,4,6.
    settings = {2: (1, b, a), 11: (1, b, a), 4: (a, 1, b), 9: (1, b, a), 5: (b, 1, a)}
    out = []
    for e, (D, C, u) in settings.items():
        ext = exterior(D, C, u, e)
        if e in (4, 11):
            inner = all_subsets([b, b + 1, E])
        elif e == 2:
            inner = {character(t) for t in [1, b, b - 1, b + 1, b + a]}
        else:
            inner = {character(t) for t in [1, b, b - 1, b + 1, b + a, E]}
        combined = {x ^ y ^ character(1 if e == 2 else E) for x in ext for y in inner}
        assert all(
            len(c) <= 4 and all(s.degree(h, b) == 1 for h in c) for c in combined
        )
        out.append(
            dict(
                root=e,
                terms=counts[e],
                conductances=list(map(str, (D, C, u))),
                exterior=display(ext),
                inner=display(inner),
                combined=display(combined),
                degrees=[sum(len(v) == j for v in combined) for j in range(5)],
            )
        )
    assert sum(r["terms"] for r in out) == 58
    return out


def pole_check():
    from itertools import product

    A, B = s.symbols("A B")
    h = A + B
    k = B + 1
    D = s.expand(k * A + B)
    permitted = {A, B, k, A + 1, h, D}
    pairs = set()
    for shift in (D / (A + 1), D / k):
        for i, j in combinations([0, h, D, shift], 2):
            n, d = s.fraction(s.cancel(i - j))
            for f, w in s.factor_list(n * d)[1]:
                assert f in permitted, f
                pairs.add(f)
    assert pairs == permitted
    # Euler reduction of the incident lengths, tracking the only edge integral
    # that a face term can ever reach.
    tuples = 0
    classes = set()
    for k1, k2, k3 in product(range(7), repeat=3):
        if k1 + k2 + k3 > 11:
            continue
        tuples += 1
        m = [6 - k1, 6 - k2, 6 - k3]
        for i in range(3):
            r, t = m[(i + 1) % 3], m[(i + 2) % 3]
            p = 7
            while r > 0:
                p -= 1
                classes.add(((i + 2) % 3, p - t))
                r -= 1
            while t > 0:
                p -= 1
                classes.add(((i + 1) % 3, p))
                t -= 1
            while p != 1:
                low = min(p, p + (1 if p < 1 else -1))
                classes.update([((i + 1) % 3, low), ((i + 2) % 3, low)])
                p += 1 if p < 1 else -1
    assert tuples == 259
    return dict(
        incident=tuples, edge_classes=len(classes), factors=sorted(map(str, pairs))
    )


def legendre():
    m, q, p = s.symbols("m q p", positive=True)
    D = lambda x: x * (1 - x) * (1 - m * x)
    y = s.sqrt(D(q))
    f = 1 / y
    g = (1 - m * q) * f
    form = s.Matrix([f, g])
    M = s.Matrix([[-1 / (2 * m), 1 / (2 * m * (1 - m))], [-1 / (2 * m), 1 / (2 * m)]])
    exact = -y / ((1 - m) * (1 - m * q))
    for r in form.diff(m) - M * form - s.Matrix([exact.diff(q), 0]):
        check(r)
    flip = s.Matrix([[1, 0], [1, -1]])
    assert (M * flip + flip * M.subs(m, 1 - m)).applyfunc(s.cancel) == s.zeros(2)
    assert M.trace() == 0
    H = s.sqrt(D(p)) * f / (q - p)
    check(
        H.diff(p)
        + s.diff(y / ((q - p) * s.sqrt(D(p))), q)
        - m * (q - p) * f / (2 * s.sqrt(D(p)))
    )
    check(
        H.diff(m)
        - s.sqrt(D(p)) / (2 * (1 - m * p)) * (g / (1 - m) + 2 * m * exact.diff(q))
    )
    # Positive two-variable control and the Legendre change of chart.
    t, z = s.symbols("t z", positive=True)
    B = t / (1 - t)
    R = b * (b + 1) * E
    check((R.subs(b, B)) * (1 - t) ** 4 - t * (1 - t) * (a + t))
    # Angular form of the a-integral after a=t/(1-t).
    check(E.subs(a, B) * (1 - t) - (b + t))
    check(
        s.diff(2 * s.asin(s.sqrt((1 - t) / (1 + b))), t) ** 2 - 1 / ((b + t) * (1 - t))
    )
    u = s.symbols("u", positive=True)
    check(
        s.diff(s.atanh(z * u / s.sqrt(1 + z**2)) / (z * s.sqrt(1 + z**2)), u)
        - 1 / (1 + z**2 * (1 - u**2))
    )
    w = s.sqrt(2) - 1
    check((1 + w) / (1 - w) - (1 + s.sqrt(2)))
    return dict(
        compact=2,
        third_kind=2,
        period_columns=2,
        pole="1/2",
        control="2*pi^2 - 8*(Li2(p) - Li2(-p)) - 8*log(1+sqrt(2))^2",
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(poles=pole_check(), transport=legendre(), charts=table()), indent=2
        )
    )
