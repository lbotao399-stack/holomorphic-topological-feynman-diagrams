"""Six divergence-free waves with determinant power k. Integer tests for all k>=2."""

from itertools import permutations, combinations, product
from collections import Counter
from math import prod, factorial
from random import Random
from functools import cache
import json

# Zero-based labels. Each row f contributes the product p_{f(i)}(u_i).
odd = (
    (1, 0, 0, 0, 0, 1),
    (1, 0, 0, 0, 1, 1),
    (1, 0, 0, 0, 1, 2),
    (1, 0, 0, 0, 2, 2),
    (1, 0, 0, 0, 2, 3),
    (1, 0, 0, 1, 2, 2),
    (1, 0, 0, 1, 2, 3),
    (1, 0, 0, 2, 3, 3),
    (1, 2, 0, 0, 1, 2),
)
even = ((1, 0, 0, 0, 1, 2), (1, 0, 0, 0, 2, 3), (1, 0, 0, 2, 2, 3))
simple = (-1, -1, 0, 0, 0)
split = (-1, -1, -1, 1, 0)


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def trace_bounds():
    symmetric = alternating = 0
    for p in permutations(range(6)):
        rest = set(range(6))
        cycles = []
        while rest:
            j = min(rest)
            n = 0
            while j in rest:
                rest.remove(j)
                n += 1
                j = p[j]
            cycles.append(n)
        t = prod(sum(q for q in cycles if r % q == 0) - 2 for r in cycles)
        symmetric += t
        alternating += sign(p) * t
    assert symmetric == 9 * factorial(6) and alternating == 3 * factorial(6)
    return [alternating, symmetric]


def orbit(f, is_odd):
    out = {}
    for p in permutations(range(6)):
        g = [None] * 6
        for i in range(6):
            g[p[i]] = p[f[i]]
        g = tuple(g)
        s = 1 if is_odd else sign(p)
        assert s == out.setdefault(g, s)
    return tuple(out.items())


@cache
def columns(is_odd):
    return tuple(orbit(f, is_odd) for f in (odd if is_odd else even))


def determinant(rows):
    # Bareiss elimination, exact divisions.
    m = [list(row) for row in rows]
    s = d = 1
    for i in range(len(m) - 1):
        h = next((j for j in range(i, len(m)) if m[j][i]), None)
        if h is None:
            return 0
        if h != i:
            m[i], m[h] = m[h], m[i]
            s = -s
        for j in range(i + 1, len(m)):
            for k in range(i + 1, len(m)):
                z = m[i][i] * m[j][k] - m[j][i] * m[i][k]
                assert z % d == 0
                m[j][k] = z // d
        d = m[i][i]
    return s * m[-1][-1]


def waves(extra, seed):
    p = [tuple(int(i == j) for i in range(5)) for j in range(5)] + [
        extra,
        tuple(-1 - x for x in extra),
    ]
    rng = Random(seed)
    u = []
    for q in p:
        v = [0] * 5
        for i, j in combinations(range(5), 2):
            a = rng.randint(-1, 1)
            v[i] += a * q[j]
            v[j] -= a * q[i]
        u.append(tuple(v))
    return p, u


def dot(p, u):
    return sum(a * b for a, b in zip(p, u))


def row(extra, seed, is_odd):
    p, u = waves(extra, seed)
    assert not any(map(sum, zip(*p))) and not any(map(dot, p, u))
    out = [[0] * len(columns(is_odd)) for _ in (0, 1)]
    minors = []
    for i, j in combinations(range(7), 2):
        rest = [t for t in range(7) if t not in (i, j)]
        q = [tuple(a + b for a, b in zip(p[i], p[j]))] + [p[t] for t in rest]
        d = determinant(q[:5])
        minors.append(d)
        assert abs(d) <= (1 if extra == simple else 2)
        if not d:
            continue
        a, b = dot(p[j], u[i]), dot(p[i], u[j])
        v = [tuple(a * r - b * s for r, s in zip(u[j], u[i]))] + [u[t] for t in rest]
        assert not any(map(dot, q, v))
        A, B, C, D, E, F = [[dot(x, y) for x in q] for y in v]
        factor = (-1) ** (i + j + (is_odd and d < 0))
        for index, terms in enumerate(columns(is_odd)):
            out[abs(d) - 1][index] += factor * sum(
                s * A[h] * B[k] * C[l] * D[m] * E[n] * F[o] for (h, k, l, m, n, o), s in terms
            )
    return out, minors


def certificate(seed):
    even_rows = [row(simple, seed + i, False)[0][0] for i in range(3)]
    odd_rows = [row(simple if i < 6 else split, seed + i, True)[0] for i in range(9)]
    assert all(not any(r[1]) for r in odd_rows[:6])
    first = determinant(even_rows)

    def value(x):
        return determinant([[a + x * b for a, b in zip(r, t)] for r, t in odd_rows])

    coeff = value(3)
    assert first and coeff
    samples = [value(x) for x in range(4)]
    assert samples == [coeff * (x - 2) ** 3 for x in range(4)]
    return dict(
        seed=seed,
        even=even_rows,
        even_det=first,
        odd=odd_rows,
        odd_det_at_0_1_2_3=samples,
        odd_coefficient=coeff,
    )


def check_four():
    """Independent two-vector two-potential equations on a five-wave frame."""

    def add(x, y, a=1, b=1):
        return tuple(a * r + b * s for r, s in zip(x, y))

    def value(args):
        (p, u), (q, v), (r, c), (s, h) = args
        d = determinant([p, q, r, c, h])
        k = add(r, s, 1, -1)
        return d * dot(q, u) * dot(p, v), d * dot(k, u) * dot(k, v)

    def differential(inputs):
        out = (0, 0)
        pieces = []
        for i, j in combinations(range(5), 2):
            if i >= 3:
                continue
            p, u = inputs[i]
            q, v = inputs[j]
            args = inputs.copy()
            if j < 3:
                # Leave the bracket in the earlier slot.
                args[i] = add(p, q), add(v, u, dot(q, u), -dot(p, v))
                del args[j]
                sign = (-1) ** j
            else:
                args[j] = add(p, q), add(v, p, dot(q, u), dot(v, u))
                del args[i]
                sign = (-1) ** (i + 1)
            term = add((0, 0), value(args), 1, sign)
            if any(term):
                pieces.append((i, j, term))
            out = add(out, term)
        return out, pieces

    e = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    p = e[:4] + [(-1,) * 5]
    counts = Counter()
    rows = []
    for labels in product(range(5), repeat=5):
        if any(labels[i] == i for i in range(3)):
            continue
        row, pieces = differential(list(zip(p, [e[i] for i in labels])))
        counts[row] += 1
        if labels in ((1, 0, 0, 1, 4), (1, 0, 4, 2, 4)):
            rows.append(dict(labels=labels, row=row, nonzero=pieces))
    assert sum(counts.values()) == 1600 and counts[(0, 0)] == 1402
    assert determinant([r["row"] for r in rows]) == 4
    return dict(histogram=sorted(counts.items()), tests=rows)


if __name__ == "__main__":
    result = dict(
        four=check_four(),
        trace_sums=trace_bounds(),
        even_maps=even,
        odd_maps=odd,
        momenta=[waves(e, 0)[0] for e in (simple, split)],
        minors=[row(e, 0, False)[1] for e in (simple, split)],
        test=certificate(100),
    )
    print(json.dumps(result, indent=2))
