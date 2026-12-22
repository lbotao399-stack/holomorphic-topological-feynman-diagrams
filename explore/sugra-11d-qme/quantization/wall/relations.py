"""Bott tests for the conormal bundle on Gr(2,5)."""

from collections import Counter
from itertools import permutations


def bott(weight, twist):
    a, b, x, y, z = weight
    v = (a + 4 + twist, b + 3 + twist, x + 2, y + 1, z)
    if len(set(v)) < 5:
        return -1
    return sum(i < j for k, i in enumerate(v) for j in v[k + 1 :])


def sign(p):
    return (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])


WEYL = [
    (a + tuple(j + 2 for j in b), sign(a) * sign(b))
    for a in permutations(range(2))
    for b in permutations(range(3))
]


def highest(char):
    """Multiply by the two Levi Weyl denominators."""
    d = Counter()
    for v in char:
        if not (v[0] >= v[1] and v[2] >= v[3] >= v[4]):
            continue
        w = sum(
            s * char[tuple(x - i + j for i, (x, j) in enumerate(zip(v, p)))]
            for p, s in WEYL
        )
        assert w >= 0
        if w:
            d[v] = w
    return d


def weight(*a):
    return tuple(a.count(i) for i in range(5))


def generators():
    # Lambda^2 of the normal covectors.
    for i in range(2, 5):
        for j in range(i + 1, 5):
            yield weight(i, j)
    # S_(2,1) on five covectors, minus one copy of U times det of the plane.
    for i in range(5):
        for j in range(i + 1, 5):
            for k in range(i, 5):
                if (i, j) != (0, 1):
                    yield weight(i, j, k)


def main():
    # Include exterior degree zero to allow all factors to have Taylor order >=2.
    C = [Counter({(0,) * 5: 1})] + [Counter() for i in range(8)]
    for m in generators():
        for n in range(8, 0, -1):
            for a, v in C[n - 1].items():
                C[n][tuple(i + j for i, j in zip(a, m))] += v
    chars = [highest(h) for h in C]
    for n, h in enumerate(chars):
        print("exterior degree", n, "Levi shapes", len(h))
    possible = set()
    for k in (1, 2):
        for p in range(1, 7):
            j = p + k
            for n in range(j + 1):
                cases = [w for w in chars[n] if bott(w, 9 - j) == p]
                if cases:
                    key = (k, j, n)
                    possible.add(key)
                    print(
                        "Tor", k, "total", j, "low", n, "degree", p, "cases", len(cases)
                    )
    assert possible == {(2, 6, 6), (2, 7, 7), (2, 8, 7), (2, 8, 8)}
    # If the Levi test leaves a case, remove one order-one conormal
    # using its two-term resolution. Exterior degree >3 ensures one exists.
    for k, j, n in sorted(possible):
        assert n > 3
        possible.remove((k, j, n))
        assert (k, j, n - 1) not in possible
        assert (k, j - 1, n - 1) not in possible
    assert not possible
    print("remaining cases", len(possible))


if __name__ == "__main__":
    main()
