"""Multiply the endpoint polynomials in the two squared distances.

Use J=K/(z-b) alongside the triangle T=F/(z-b). Each lifted factor
contributes one z-b. Restore the original letters once after summation.
"""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from math import factorial
from flint import fmpq as Q, fmpq_mpoly_ctx
from blocks import check
from terminal import ep

m = ep.multiply
ctx = fmpq_mpoly_ctx.get(("A", "E", "U", "V", "T", "G", "J"))
A, E, U, V, T, G, J = ctx.gens()
x = 1 + A - E
D = x * x - 4 * A


@cache
def orbit(i, even):
    """z^i+b^i for even parity, (z^i-b^i)/(z-b) otherwise."""
    if i == 0:
        return ctx.constant(2 * even)
    if i == 1:
        return x if even else ctx.constant(1)
    return x * orbit(i - 1, even) - A * orbit(i - 2, even)


@lru_cache(32768)
def basis(i, j, k, l, n, g, h):
    check(n + h <= 1, "Single endpoint power")
    check(i != j or n + h == 1, "Reflection parity")
    p = A**j * U**k * V**l * T**n * G**g * J**h
    return p if i == j else orbit(i - j, n + h) * p


def transform(left):
    """Divide the ladder polynomial by z-b, verifying every swapped partner."""
    terms = left.to_dict()
    total = ctx.constant(0)
    for powers, c in terms.items():
        i, j, k, l, n, g, h = map(int, powers)
        if i != j:
            partner = terms.get((j, i, k, l, n, g, h))
            check(partner == (c if n + h else -c), "Ladder reflection")
        if i >= j:
            total += c * basis(i, j, k, l, n, g, h)
    return total


def restore(t):
    """Multiply by (z-b)^2 and restore T=F/(z-b) and J=K/(z-b)."""
    grouped = defaultdict(dict)
    for p, c in t.terms():
        q = tuple(map(int, p))
        a = 2 - q[4] - q[6]
        check(a >= 0, "Excess denominator")
        grouped[a][q] = c
    return sum(
        ctx.from_dict(g).compose(m.A, m.E, m.U, m.V, m.F, m.G, m.K) * m.W**a
        for a, g in grouped.items()
    )


def plane(weights, denominator, proof):
    groups = defaultdict(Counter)
    for (h, left, right), c in weights.items():
        tag, gamma = ep.shape(h, left)
        groups[tag][right] += gamma * c
    proof["groups"] = dict(Counter(t[0] for t in groups))
    total = ctx.constant(0)
    for (kind, *args), group in groups.items():
        inner = sum(c * ep.aligned(r) for r, c in group.items() if c)
        if not inner:
            continue
        right = inner.compose(A, E, U, V, T)
        if kind == "path":
            left = transform(m.A * m.path(8, tuple(args), 0))
        else:
            p, a, b, d = ep.star.star(8, *args)
            left = p.compose(A, E, U, V, T) * A ** (7 - a) * E ** (7 - b) * D ** (6 - d)
        total += left * right
    return list(
        m.rows(restore(total) * Q(-1, factorial(14) * denominator), (14, 14, 12))
    )
