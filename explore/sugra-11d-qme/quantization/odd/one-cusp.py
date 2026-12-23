"""Cusp normal weights, Hamiltonian exterior bounds and three preimages."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement

wt = (5, 2, -4)
base = ((2, 0, 1), (0, 3, 0))
assert all(sum(i * m for i, m in zip(a, wt)) == 6 for a in base)
terms = set(combinations_with_replacement(range(3), 3))
tangent = {
    tuple(sorted((i, j, k)))
    for i, j in ((0, 0), (0, 2), (1, 1))
    for k in range(3)
}
normal = sorted(terms - tangent)
assert normal == [(1, 2, 2), (2, 2, 2)]
for t in normal:
    m = sum(wt[j] for j in t)
    print("normal", t, "weight", m - 6, "tail factor", 1 - Fraction(m, 6))


def cost(t):
    p, k = t
    return 3 * p + k - 1


def ext(n, max_cost, ls):
    if not n:
        yield ()
    for j, a in enumerate(ls):
        if cost(a) * n > max_cost or not n:
            break
        for b in ext(n - 1, max_cost - cost(a), ls[j + 1 :]):
            yield (a,) + b


letters = sorted(
    [(p, k) for p in range(6) for k in range(17) if (p, k) != (0, 1)],
    key=lambda a: (cost(a), a),
)
assert cost(letters[0]) == -1
for n in (6, 8, 12):
    print("minimum", n, sum(map(cost, letters[:n])))
assert not list(ext(6, 9, letters))
assert not list(ext(8, 14, letters))
positive = [a for a in letters if a == (0, 0) or a[0] > 0]
assert not list(ext(5, 9, positive))
target = list(ext(4, 9, positive))
assert len(target) == 3
T = (0, 0)
for t in target:
    assert t[:3] == (T, (1, 0), (1, 1))
    assert 0 <= 9 - sum(map(cost, t)) <= 1


def bracket(a, b):
    p, k = a
    q, j = b
    coeff = (p + q + 1) * (Fraction(j, q + 1) - Fraction(k, p + 1))
    return (p + q, k + j - 1), coeff


def entry(t, source):
    total = 0
    for i, j in combinations(range(4), 2):
        c, h = bracket(t[i], t[j])
        args = (c,) + tuple(a for l, a in enumerate(t) if l not in (i, j))
        if set(args) != set(source):
            continue
        parity = sum(
            source.index(a) > source.index(b) for a, b in combinations(args, 2)
        )
        total += (-1) ** (i + j + parity) * h
    return total


for t in target:
    source = (T, (2, 0), t[3]) if t[3][0] == 1 else (T, (3, 0), (1, 0))
    assert sum(map(cost, t)) == sum(map(cost, source))
    row = [entry(v, source) for v in target]
    assert [v for h, v in zip(row, target) if h] == [t]
    print("from", source, "to", t, "bracket", entry(t, source))
