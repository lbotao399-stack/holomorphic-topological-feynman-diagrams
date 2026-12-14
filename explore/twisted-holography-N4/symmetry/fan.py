"""Integrate the punctured principal symbol directly over labeled fan cotrees."""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial as fact, lcm, prod
import json
from flint import fmpz_mpoly_ctx


def angular(poly, g):
    """Independent unnormalized moments in the split resistance coordinates."""
    tables = []
    for i, d in enumerate(poly.degrees()):
        if i < g:
            row = [Q(1, 2 * (g - 1 - i) + p + 1) for p in range(d + 1)]
        else:
            row = [
                Q(2, k * (k + 1) * (k + 2))
                for k in range(2 * (i - g) + 2, 2 * (i - g) + 3 + d)
            ]
        scale = lcm(*(x.denominator for x in row))
        tables.append((scale, [int(x * scale) for x in row]))
    mass = Q(2**g * fact(g), fact(2 * g) * fact(g + 1) * fact(2 * g + 1))
    assert prod(Q(r[0], den) for den, r in tables) == mass
    numerator = sum(
        int(c) * prod(r[int(a)] for a, (_, r) in zip(e, tables, strict=True))
        for e, c in poly.terms()
    )
    return Q(numerator, prod(den for den, r in tables))


def cotrees(g, edges, ell, b, one):
    for missing in combinations(range(len(edges)), g):
        reached = {-1}
        for _ in range(g + 1):
            for j, (a, h) in enumerate(edges):
                if j not in missing and (a in reached or h in reached):
                    reached.update((a, h))
        if len(reached) != g + 2:
            continue
        # Product of deleted lengths divided by the full Kirchhoff polynomial.
        m = one
        for j in range(g):
            d = sum(i <= 2 * j for i in missing) - j
            chain, spoke = int(2 * j + 1 in missing), int(2 * j + 2 in missing)
            assert 0 <= d <= 1 - chain
            m *= (
                ell[j] ** d
                * (1 - ell[j]) ** chain
                * b[j] ** (1 - d - chain)
                * (1 - b[j]) ** (1 - spoke)
            )
        yield missing, m


def integrate(g):
    ctx = fmpz_mpoly_ctx.get(tuple("r" + str(i) for i in range(2 * g)))
    one = ctx.constant(1)
    ell, b = ctx.gens()[:g], ctx.gens()[g:]
    edges = [(-1, 0)]
    for i in range(g):
        edges.extend([(i, i + 1), (-1, i + 1)])
    trees = list(cotrees(g, edges, ell, b, one))
    assert sum(m for _, m in trees) == 1
    voltage = [prod(ell[j:], start=one) for j in range(g + 1)] + [0 * one]
    total = Q(0)
    per_spoke = []
    plain = Q(0)
    for k in range(g + 1):
        prefix = [int(k == 0) * one]
        for j in range(g):
            prefix.append(b[j] * prefix[-1] + (1 - b[j]) * int(j + 1 == k))
        h = prefix.copy()
        for j in reversed(range(g)):
            h[j] = (1 - ell[j]) * prefix[j] + ell[j] * h[j + 1]
        w, v, z = [], [], []
        for a, c in edges:
            x = (h[a] if a >= 0 else one * int(c == k)) - h[g]
            y = h[c] - h[g]
            u, t = voltage[a], voltage[c]
            w.append(x * x + x * y + y * y)
            v.append(
                u * (3 * x * x + 2 * x * y + y * y)
                + t * (x * x + 2 * x * y + 3 * y * y)
            )
            z.append(u + t)
        first, second = 0 * one, 0 * one
        for missing, m in trees:
            first += m * prod(w[i] for i in missing)
            second += m * sum(
                v[i] * prod(w[j] for j in missing if j != i) for i in missing
            )
        if k == 0:
            plain = angular(
                sum(m * sum(z[i] for i in missing) for missing, m in trees), g
            )
            plain *= Q(fact(g) ** 3, 2 * g)
            assert plain == Q(fact(g), 2**g * (g + 1) * fact(2 * g + 1))
        value = angular(first * second, g) * Q(fact(g) ** 3 * fact(4 * g), 4 * g * 9**g)
        assert 0 < value < plain * fact(4 * g)
        total += value
        per_spoke.append(str(value))
    return dict(
        genus=g,
        trees=len(trees),
        undifferentiated=str(plain),
        spokes=per_spoke,
        residue=str(total / (g + 1)),
    )


if __name__ == "__main__":
    print(json.dumps([integrate(g) for g in (1, 2, 3)], indent=2))
