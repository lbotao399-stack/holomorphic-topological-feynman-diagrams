"""Seven one-order certificates with separate endpoint scales."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx

BASE = Path(__file__).resolve().parents[3]
ROWS = json.loads(
    (BASE / "notes/reviews/2026-12-13-source-support-weight.json").read_bytes()
)["cores"]
ORDERS = {
    17: (2, 5, 9, 0, 1, 4, 3, 6, 8, 7, 11, 10),
    34: (1, 4, 7, 0, 2, 3, 9, 8, 10, 12, 5, 11, 6),
    38: (1, 4, 7, 0, 2, 5, 8, 6, 11, 12, 9, 10, 3),
    54: (2, 3, 8, 9, 10, 0, 5, 12, 4, 13, 11, 7, 1, 6),
    61: (0, 4, 5, 1, 6, 2, 3, 9, 7, 8, 10, 11, 12, 13),
    66: (0, 3, 4, 9, 10, 11, 1, 2, 5, 7, 6, 12, 8, 13, 14),
    71: (3, 4, 9, 0, 10, 11, 1, 6, 13, 5, 14, 12, 8, 2, 7),
}
DUAL = {54, 71}


def check(test, msg):
    if not test:
        raise ValueError(msg)


def digest(value):
    return sha256(
        json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def complements(edges):
    n = max(max(e) for e in edges) + 1
    for choice in combinations(range(len(edges)), n - 1):
        labels = list(range(n))
        for j in choice:
            a, b = edges[j]
            u, v = labels[a], labels[b]
            if u == v:
                break
            labels = [u if w == v else w for w in labels]
        else:
            yield tuple(int(j not in choice) for j in range(len(edges)))


def polynomial_data(P):
    return [sorted((tuple(map(int, k)), int(v)) for k, v in f.terms()) for f in P]


def divide(P, L, j, x):
    """Definition 3.6.12 with the two endpoint nodes joined to every factor."""
    factors = {}
    images = {(-2, -1): set()}

    def put(a, b, f):
        label = set()
        if f:
            c, terms = f.factor()
            check(c * prod(g**k for g, k in terms) == f, "Factorization")
            for g, k in terms:
                if len(g) > 1:
                    g = -g if g.leading_coefficient() < 0 else g
                    key = str(g)
                    factors[key] = g
                    label.add(key)
        images[a, b] = label

    data = []
    for k, f in enumerate(P):
        c = f.derivative(j)
        b = f - x * c
        data.append((b, c))
        put(-2, k, b)
        put(-1, k, c if c else b)
    for a, b in sorted(L):
        h, t = data[a]
        u, v = data[b]
        put(a, b, t * u - v * h)
    ids = {key: k for k, key in enumerate(sorted(factors))}
    nextL = set()
    for (a, b), ab in images.items():
        for c in range(b + 1, len(P)):
            if (a, c) in images and (b, c) in images:
                group = ab | images[a, c] | images[b, c]
                nextL.update(combinations(sorted(ids[s] for s in group), 2))
    return [factors[name] for name in ids], nextL


def scales(P, j, x, after, *, signed=False):
    def lead(f):
        return min((tuple(int(p[k]) for k in after), int(c)) for p, c in f.terms())

    counts = defaultdict(Counter)
    for f in P:
        check(f.degrees()[j] <= 1, "Linearity")
        a = f.derivative(j)
        if a:
            u, b = lead(f - a * x)
            v, c = lead(a)
            key = tuple(t - s for t, s in zip(u, v))
            check(sum(key) == 1 and (abs(b) == abs(c) or (signed and abs(b) == 2 * abs(c))), "Leading ratio")
            counts[key][-b // c] += 1
    result = []
    for u, counts_here in sorted(counts.items()):
        if not signed:
            check(len(counts_here) == 1, "One nonzero letter per scale")
        else:
            check(
                any(set(counts_here) <= group for group in ({-1, 1}, {-1, -2}, {1, 2})),
                "Two-point alphabet",
            )
        # The very last time is the fixed positive projective scale.
        correction = sum(
            (Fraction(c, 8 ** (k + 1)) for k, c in enumerate(u[:-1])), Fraction(0)
        )
        check(abs(correction) < Fraction(1, 2), "Contour phase")
        for sign, n in sorted(counts_here.items()):
            result.append([u, sign, n])
    return result


def star(U, edges, order, X):
    s = order[:3]
    (v,) = set.intersection(*(set(edges[i]) for i in s))
    check(sum(v in e for e in edges) == 3, "Trivalent")
    x, y, z = [X[k] for k in s]
    n = U.total_degree()
    A = U.derivative(s[0]).derivative(s[1])
    tail = U - A * (x * y + x * z + y * z)
    B, C, D = [tail.derivative(i) for i in s]
    a, b, c = (C + D - B) // 2, (D + B - C) // 2, (B + C - D) // 2
    E = tail - x * B - y * C - z * D
    check(A * E == a * b + b * c + c * a, "Star identity")
    check(
        A * U
        == (x * A + a) * (y * A + b)
        + (y * A + b) * (z * A + c)
        + (z * A + c) * (x * A + a),
        "Shifted arms",
    )
    pieces = [A, a, b, c, B, C, D, E]
    for f in pieces:
        check(
            f and all(t > 0 for t in f.coeffs()) and max(f.degrees()) <= 1,
            "Positive multilinear arms",
        )
    m = len(edges)
    reverse = m < 2 * n
    degree = lambda f: m - 3 - f.total_degree() if reverse else f.total_degree()
    degrees = [int(degree(g)) for g in pieces[:4]]
    check(
        (
            degrees == [m - n - 1, m - n - 2, m - n - 2, m - n - 2]
            if reverse
            else degrees == [n - 2, n - 1, n - 1, n - 1]
        ),
        "Degrees",
    )
    check((degrees[0] + degrees[1] <= m - 4) == (m != 2 * n), "Residue degree")
    return pieces, dict(
        center=v, reverse=reverse, degrees=degrees, terms=list(map(len, pieces))
    )


def certificate(i, order, *, signed=False):
    row = ROWS[i]
    edges = row["dual"]["edges"] if i in DUAL else row["edges"]
    n = len(edges)
    check(sorted(order) == list(range(n)), "Permutation")
    ctx = fmpz_mpoly_ctx.get(tuple(f"x{j}" for j in range(n)))
    X = ctx.gens()
    U = ctx.from_dict({p: 1 for p in complements(edges)})
    if i in DUAL:
        primal = ctx.from_dict(
            {tuple(1 - x for x in p): 1 for p in complements(row["edges"])}
        )
        check(U == primal, "Reciprocity")
    loops = int(U.total_degree())
    check(loops == (n - 6 if i in DUAL else 6), "Loop count")
    pieces, arms = star(U, edges, order, X)
    P, L = [U], set()
    steps = []
    for t, j in enumerate(order[:-1]):
        roots = scales(P, j, X[j], order[t + 1 :], signed=signed)
        steps.append(
            dict(
                edge=j,
                divisors=len(P),
                compatible=len(L),
                sha256=digest([polynomial_data(P), sorted(L)]),
                scales=roots,
            )
        )
        P, L = divide(P, L, j, X[j])
        if t == 2:
            for item in pieces:
                check(
                    all(len(g) == 1 or g in P or -g in P for g, k in item.factor()[1]),
                    "Arm factors",
                )
    check(not P and not L, "Terminal divisors")
    return dict(
        case=i,
        dual=i in DUAL,
        loops=loops,
        trees=len(U),
        order=order,
        star=arms,
        steps=steps,
        weight=n - 3 - int(n != 2 * loops),
    )


def main():
    changing = json.loads(Path(__file__).with_name("changing.json").read_bytes())[
        "rows"
    ]
    check(all(not changing[i]["weight"] for i in ORDERS), "New coverage")
    return [certificate(i, order) for i, order in ORDERS.items()]


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, sort_keys=True))
