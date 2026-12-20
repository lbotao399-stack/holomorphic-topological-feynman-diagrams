"""Direct oriented row minors and real-position moments of the specified quarter-space graph."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import prod

from flint import fmpq as Q
from flint import fmpq_mat as Matrix

EDGES = [
    (0, 5),
    (5, 1),
    (5, 7),
    (6, 8),
    (8, 7),
    (6, 9),
    (9, 7),
    (1, 6),
    (2, 8),
    (3, 9),
    (4, 5),
]
ETA = [
    tuple(1 if c == "+" else -1 for c in word)
    for word in ("-++++--++++", "+++++++++++", "-+--+-+----")
]
CLASSES = list(product((1, -1), repeat=2))


def rows(axis, signs):
    bulk = range(5 if axis == 2 else 1, 10)
    sigma = [1] * len(EDGES)
    sigma[4], sigma[6] = signs
    return Matrix(
        [
            [int(i == v) - sigma[e] * int(j == v) for v in bulk]
            for e, (i, j) in enumerate(EDGES)
        ]
    )


def coefficient(axis, signs, times):
    b = rows(axis, signs)
    n = b.ncols()
    t = Matrix(11, 11)
    for e, x in enumerate(times):
        t[e, e] = Q(1) / x
    lap = b.transpose() * t * b
    covariance = t * b * lap.inv() * b.transpose() * t / 2

    @lru_cache(None)
    def moment(word):
        if not word:
            return Q(1)
        return sum(
            covariance[word[0], word[j]] * moment(word[1:j] + word[j + 1 :])
            for j in range(1, len(word))
        )

    terms = {}
    weight = prod(ETA[axis][e] for e, s in zip((4, 6), signs) if s == -1)
    for subset in combinations(range(1, 11), 11 - n):
        # The coordinate columns precede the selected time columns.
        minor = Matrix(
            [[b[e, j] for j in range(n)] for e in range(11) if e not in subset]
        ).det()
        if not minor:
            continue
        value = (
            weight * (-1) ** (sum(subset) + sum(range(n, 11))) * minor * moment(subset)
        )
        if value:
            terms[subset] = value
    return lap.det() * prod(times), terms


def odd_order(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


def combined(a, b, c):
    order = [3 * e + d for d in range(3) for e in range(11)]
    positions = [(d, v) for d, start in enumerate((1, 1, 5)) for v in range(start, 10)]
    global_order = positions + [(3, e) for e in range(1, 11)]
    total = 0
    for s, u in a.items():
        for t, v in b.items():
            if set(s) & set(t):
                continue
            r = tuple(k for k in range(1, 11) if k not in s and k not in t)
            if r not in c:
                continue
            columns = []
            for d, subset in enumerate([s, t, r]):
                columns.extend(i for i, p in enumerate(global_order) if p[0] == d)
                columns.extend(global_order.index((3, e)) for e in subset)
            total += odd_order(columns) * u * v * c[r]
    return odd_order(order) * total


def evaluate(times):
    coeffs = [
        [coefficient(i, signs, times) for signs in (CLASSES if i != 1 else [(1, 1)])]
        for i in range(3)
    ]
    raw = defaultdict(int)
    for (u, a), (v, b), (w, c) in product(*coeffs):
        z = combined(a, b, c)
        raw[(u, v, w)] += z
    return {x: 16 * y for x, y in raw.items() if y}


def main():
    unit = evaluate([1] * 11)
    expected = {
        (44, 16, 159): 64 * Q(64005, 419237632),
        (44, 16, 175): 64 * Q(269, 1760000),
    }
    assert unit == expected
    print("All times one, radical denominators and coefficients", sorted(unit.items()))
    negative = evaluate([20, 20, 1, 20, 1, 1, 20, 1, 1, 1, 20])
    assert len(negative) == 2 and max(negative.values()) < 0
    print(
        "Negative control, radical denominators and coefficients",
        sorted(negative.items()),
    )
    assert odd_order([3 * e + d for d in range(3) for e in range(11)]) == -1
    print("Edge-major row sign -1, orbit factor 16, closed slot factor 1/1024")


if __name__ == "__main__":
    main()
