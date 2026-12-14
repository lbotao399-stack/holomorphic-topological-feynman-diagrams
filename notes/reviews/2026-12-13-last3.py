"""Independent parity enumeration for the marked K3 terminal integral."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import sympy as s

work = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
a, b, v, q, p, m, A, B = s.symbols("a b v q p m A B")
E = a * b + a + b


def check(value):
    assert s.cancel(value) == 0


def character(value):
    # Unique monic polynomials in b over Q(a).
    n, d = s.fraction(s.cancel(value))
    f = s.Poly(n * d, b, domain=s.QQ.frac_field(a))
    return frozenset(
        factor.monic().as_expr() for factor, e in f.factor_list()[1] if e % 2
    )


def classes(root, conductances):
    D, C, u = map(s.sympify, conductances)
    S = 1 if root == 2 else C - v
    # Lower classes after w are read off independently at the endpoints,
    # K=0 and infinity, not from the serialized character table.
    states = [D * u * v * S, -u * S, -(u + v) * S, (D + v) * S, v * S]
    corners = [0, C, -u, -D, -u * D / (u + D), s.oo]
    exterior = set()
    for F, v0 in product(states, corners):
        if v0 == s.oo:
            if s.degree(F, v) % 2:
                continue
            R = s.LC(F, v)
        else:
            R = F.subs(v, v0)
        if R != 0:
            exterior.add(character(R))
    if root in (11, 4):
        factors = [
            b**i * (b + 1) ** j * E**k for i, j, k in product(range(2), repeat=3)
        ]
    elif root == 2:
        factors = [1, b, b - 1, b + 1, b + a]
    else:
        factors = [1, b, b - 1, b + 1, b + a, E]
    inner = set(map(character, factors))
    common = character(1 if root == 2 else E)
    full = {x ^ y ^ common for x, y in product(exterior, inner)}
    return exterior, inner, full


def pivots():
    D = A * B + A + B
    denoms = set()
    for shift in (D / (A + 1), D / (B + 1)):
        for x, y in combinations([0, A + B, D, shift], 2):
            for term in s.fraction(s.cancel(x - y)):
                denoms.update(
                    s.Poly(factor, A, B).monic().as_expr()
                    for factor, _ in s.factor_list(term)[1]
                )
    assert denoms == {A, B, A + 1, B + 1, A + B, D}
    for Z in (a * b / (a + b), a / (b * (1 + a)), a * (b + 1) / b):
        assert character(1 + Z) in (character(E / (a + b)), character(E / b))
    # Derivative of the Legendre basis, with the square root cleared.
    R = q * (1 - q) * (1 - m * q)
    for h, t in ((1, 0), (1 - m * q, 1)):
        op = s.diff(h, m) - h * s.diff(R, m) / (2 * R)
        if t:
            check(op + q / 2)
        else:
            correction = -1 / ((1 - m) * (1 - m * q))
            check(
                op
                - (1 - q) / (2 * (1 - m))
                - R * correction.diff(q)
                - R.diff(q) * correction / 2
            )
    P = R.subs(q, p)
    check(
        P.diff(p) / (2 * (q - p))
        + P / (q - p) ** 2
        - (R / (q - p) ** 2 - R.diff(q) / (2 * (q - p)))
        - m * (q - p) / 2
    )
    check((P.diff(m) / P - R.diff(m) / R) / (q - p) - 1 / ((1 - m * q) * (1 - m * p)))
    return sorted(map(str, denoms))


def verify():
    counts = Counter()
    for n, k, _ in json.loads((work / "ten5.json").read_bytes())["graph"][
        "marks"
    ].values():
        counts[k] += n
    specs = {2: (1, b, a), 11: (1, b, a), 4: (a, 1, b), 9: (1, b, a), 5: (b, 1, a)}
    assert sum(counts.values()) == 58 and set(counts) == set(specs)
    refs = {
        row["root"]: row
        for row in json.loads((work / "last3.json").read_bytes())["charts"]
    }
    summary = {}
    for root, conductances in specs.items():
        ex, ix, full = classes(root, conductances)
        for key, got in [("exterior", ex), ("inner", ix), ("combined", full)]:
            assert got == {character(s.sympify(expr)) for expr in refs[root][key]}
        degrees = [sum(len(c) == i for c in full) for i in range(5)]
        assert sum(degrees) == len(full) and degrees == refs[root]["degrees"]
        summary[root] = dict(
            marks=counts[root], exterior=len(ex), inner=len(ix), degree_counts=degrees
        )
    return dict(poles=pivots(), rows=summary)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
