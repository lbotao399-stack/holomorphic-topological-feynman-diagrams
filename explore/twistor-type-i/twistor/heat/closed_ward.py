"""The pure four-vector identity over Z, with arbitrary weighted vectors.

The action unit is N lambda^3 / 384. The anomaly unit is N lambda^4 / 384.
No specialization of the input momenta or vector polarizations is used.
"""

import json
from itertools import permutations, combinations
from hashlib import sha256
from math import prod
from flint import fmpz_mpoly_ctx

# Momentum triples are in the order listed in closed_ward.md.
# Divide a permutation sum by the stabilizer to include each term once.
LINEAR = (
    ("000", 12, 2),
    ("001", 18, 1),
    ("002", 3, 1),
    ("012", -26, 6),
    ("021", 44, 2),
    ("100", 24, 1),
    ("120", -8, 3),
)
QUADRATIC = (
    ("004", -6, 1),
    ("104", -12, 2),
    ("134", -9, 1),
    ("140", 3, 1),
    ("141", 3, 1),
    ("144", -3, 1),
)


def sign(p):
    return (-1) ** sum(i > j for i, j in combinations(p, 2))


def dot(u, k):
    return sum(x * y for x, y in zip(u, k))


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def scale(c, v):
    return tuple(c * x for x in v)


def det(x, y, z):
    return sum(
        sign(p) * x[i] * y[j] * z[l] for p in permutations(range(3)) for i, j, l in [p]
    )


def seed(u, k, h):
    if len(h) not in (1, 2):
        return 0
    value = 0
    for p in permutations(range(3)):
        for s in permutations(h):
            momenta = [k[i] for i in p] + list(s)
            factors = [[dot(u[i], x) for x in momenta] for i in p]
            area = (
                det(*momenta[:3])
                if len(h) == 1
                else det(momenta[0], momenta[1], momenta[3])
            )
            for order, c, mult in LINEAR if len(h) == 1 else QUADRATIC:
                # Accumulate in units of one third of the action unit.
                assert (3 * c) % mult == 0
                value += (
                    (3 * c // mult)
                    * sign(p)
                    * area
                    * prod(factors[i][int(j)] for i, j in enumerate(order))
                )
    assert not value or all(c % 3 == 0 for c in value.coeffs())
    return value // 3


def omit(items, i):
    return items[:i] + items[i + 1 :]


def variation(u, k, h):
    scalar = advection = bracket = 0
    for i in range(4):
        v, q = omit(u, i), omit(k, i)
        scalar += (-1) ** i * dot(u[i], k[i]) * seed(v, q, h + [k[i]])
        for a, r in enumerate(h):
            advection -= (
                (-1) ** i * dot(u[i], r) * seed(v, q, omit(h, a) + [add(r, k[i])])
            )
    for i, j in combinations(range(4), 2):
        l, m = sorted(set(range(4)) - {i, j})
        b = add(scale(dot(u[i], k[j]), u[j]), scale(-dot(u[j], k[i]), u[i]))
        bracket += (-1) ** (i + j) * seed(
            [b, u[l], u[m]], [add(k[i], k[j]), k[l], k[m]], h
        )
    return scalar, advection, bracket


def tree(u, k, h):
    def current(i, j, a):
        # Twice the variational derivative of the stripped first correction.
        z = a[0] if a else scale(-1, add(k[i], k[j]))
        return add(
            scale(dot(u[i], k[j]) * dot(u[j], z), k[i]),
            scale(-dot(u[j], k[i]) * dot(u[i], z), k[j]),
        )

    v = 0
    for j in range(1, 4):
        l, m = sorted(set(range(4)) - {0, j})
        for mask in range(2 ** len(h)):
            left = [x for i, x in enumerate(h) if (mask >> i) & 1]
            right = [x for i, x in enumerate(h) if not (mask >> i) & 1]
            if max(len(left), len(right)) <= 1:
                q = add(k[0], k[j])
                if left:
                    q = add(q, left[0])
                v += (
                    12
                    * (-1) ** (j - 1)
                    * det(current(0, j, left), current(l, m, right), q)
                )
    return v


def boxes(u, k):
    v = 0
    for p in permutations(range(4)):
        fixed = sum(i == j for i, j in enumerate(p))
        weight = {4: -40, 2: 24, 1: -16}.get(
            fixed, 40 if all(p[p[i]] == i for i in range(4)) else 8
        )
        v += weight * prod(dot(u[i], k[p[i]]) for i in range(4))
    return v * det(*k[:3])


def stats(p):
    if not p:
        return {"terms": 0}
    terms = sorted((list(map(int, m)), int(c)) for m, c in p.terms())
    return {
        "terms": len(terms),
        "norm": sum(abs(c) for _, c in terms),
        "sha256": sha256(json.dumps(terms, separators=(",", ":")).encode()).hexdigest(),
    }


def run(n):
    names = [
        a + str(i) + str(j)
        for a, d in (("u", 4), ("k", 3), ("h", n))
        for i in range(d)
        for j in range(3)
    ]
    ring = fmpz_mpoly_ctx.get(tuple(names))
    x = iter(ring.gens())
    vectors = lambda count: [tuple(next(x) for j in range(3)) for i in range(count)]
    u, k, h = vectors(4), vectors(3), vectors(n)
    k += [tuple(-sum(row) for row in zip(*(k + h)))]
    b = boxes(u, k) if n == 0 else 0
    r = tree(u, k, h)
    d, a, c = variation(u, k, h)
    assert b + r + d + a + c == 0
    return {
        key: stats(poly)
        for key, poly in zip(
            ("boxes", "tree", "scalar", "advection", "bracket"), (b, r, d, a, c)
        )
    }


if __name__ == "__main__":
    print(json.dumps([run(i) for i in range(3)], indent=2))
