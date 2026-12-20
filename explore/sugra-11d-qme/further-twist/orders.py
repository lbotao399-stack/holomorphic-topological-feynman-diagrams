"""Full planar Hamiltonian complexes and collision degrees for the further twist."""

from collections import defaultdict
from itertools import combinations, product
from math import gcd


def monomials(total):
    # The two translations each cost -1. All other inputs have cost >= 0.
    letters = [(i, h - i) for h in range(1, total + 5) for i in range(h + 1)]

    def extend(word, start, left, charge):
        if not left and not charge:
            yield word
        for t in range(start, len(letters)):
            i, j = letters[t]
            cost = i + j - 2
            if cost > left and cost >= 0:
                break
            yield from extend(word + ((i, j),), t + 1, left - cost, charge + i - j)

    return extend((), 0, total, 0)


def boundary(word):
    out = defaultdict(int)
    for i, j in combinations(range(len(word)), 2):
        (u, v), (x, y) = word[i], word[j]
        c = u * y - v * x
        z = (u + x - 1, v + y - 1)
        if not c or z == (0, 0):
            continue
        rest = word[:i] + word[i + 1 : j] + word[j + 1 :]
        if z in rest:
            continue
        pos = sum((sum(w), w) < (sum(z), z) for w in rest)
        new = rest[:pos] + (z,) + rest[pos:]
        out[new] += (-1) ** (i + j + pos) * c
    return {w: c for w, c in out.items() if c}


def rank(columns, rows):
    pivot = {}
    for col in sorted(columns, key=len):
        x = {rows[w]: c for w, c in col.items()}
        while x:
            i = max(x)
            if i not in pivot:
                pivot[i] = x
                break
            y = pivot[i]
            a, b = x[i], y[i]
            x = {j: b * t for j, t in x.items()}
            for j, t in y.items():
                x[j] = x.get(j, 0) - a * t
            content = gcd(*x.values())
            x = {j: t // content for j, t in x.items() if t}
    return len(pivot)


def planar(total):
    by_degree = defaultdict(dict)
    for w in monomials(total):
        by_degree[len(w)][w] = boundary(w)
    dims, ranks = [], []
    for degree in range(max(by_degree) + 1):
        domain = by_degree[degree]
        target = by_degree[degree - 1]
        for col in domain.values():
            twice = defaultdict(int)
            for w, c in col.items():
                for term, value in target[w].items():
                    twice[term] += c * value
            assert not any(twice.values())
        dims.append(len(domain))
        rows = {w: i for i, w in enumerate(target)}
        ranks.append(rank(domain.values(), rows))
    assert dims == [x + y for x, y in zip(ranks, ranks[1:] + [0])]
    print("Hamiltonian weight", total, "zero diagonal weight")
    print("  dimensions", *dims)
    print("  chain ranks", *ranks)


def charges():
    # r = sum(order - 1). Diagonal dt/t counts as one order-one vector.
    checks = []
    for k, d, ext in product(range(1, 65), (3, 4), range(6)):
        weight = 10 * k - 5 - 2 * ext
        if weight % 5:
            continue
        background = -weight // 5
        r = -2 * background
        count = d + 2 * k + ext - background
        assert 2 * r - background == weight and 3 * r + 6 * background == 0
        if r >= 2 * count - 18:
            checks.append((k, d, ext, count, r))
    assert checks == [
        (1, 3, 0, 6, 2),
        (1, 4, 0, 7, 2),
        (2, 3, 0, 10, 6),
        (2, 4, 0, 11, 6),
        (3, 3, 0, 14, 10),
    ]
    print("survive first bound (order, degree offset, exterior, vectors, weight)")
    for row in checks:
        print(" ", *row)
    lower = [h - 2 for h in range(1, 5) for _ in range(h + 1)]
    assert sum(lower[:13]) == 10 and sum(lower[:14]) == 12
    weights = [sum(c) for c in combinations(range(-4, 5, 2), 4)]
    assert weights.count(0) - weights.count(2) == 0
    print("weight ten, length thirteen, diagonal weights", *sorted(weights))


def contacts():
    count = 0
    for s, curvature, power in product(range(33), repeat=3):
        # power is the aggregate input power of the two-loop parameter.
        vertices, edges = 10 * s + 2, 12 * s + 1
        k = curvature + 3 * power
        out = k + 3 * s
        assert 5 * edges == 6 * (vertices - 1) - 1
        assert 3 * vertices + 2 * k - 2 * edges == 4 + 2 * out
        assert -5 * vertices + 10 * k + 5 * edges + 20 * s == 10 * out - 5
        assert edges - vertices + 2 * power == 2 * (power + s) - 1
        count += 1
    print("contacts, three gradings", count)


if __name__ == "__main__":
    planar(2)
    planar(6)
    charges()
    contacts()
