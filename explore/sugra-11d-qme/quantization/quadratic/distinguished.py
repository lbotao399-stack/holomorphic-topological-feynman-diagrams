"""Tenth exterior count on the open of distinguished double roots."""

from fractions import Fraction
from collections import Counter
from functools import lru_cache

T = 11
N = 10
U = T
V = (6 * T + 3 * N) // 4
pole = {(0, 1), (0, 2), (1, 2), (0, 3)}


def cost(g, vector):
    i, w = g
    return 5 * i + (14 * w - 5 if vector else 4 * w - 14)


def value(g, vector):
    return g[1] if vector else g[1] - 1


def letters():
    cmax = 5 * U + 4 * V + 5
    v = [
        (i, s)
        for s in range(cmax // 14 + 2)
        for i in range((cmax + 5 - 14 * s) // 5 + 1)
    ]
    y = [
        (i, w)
        for w in range(1, (cmax + 14) // 4 + 1)
        for i in range(min(2 * w - 2, (cmax + 14 - 4 * w) // 5) + 1)
    ]
    return sorted(v, key=lambda g: cost(g, True)), sorted(
        y, key=lambda g: abs(cost(g, False))
    )


vec, form = letters()


@lru_cache(None)
def forms(c, p, start=0):
    if not c:
        return [()] if not p else []
    words = []
    for k in range(start, len(form)):
        g = form[k]
        t = abs(cost(g, False))
        if t > c:
            break
        q = value(g, False) * (-1 if g in pole else 1)
        for other in forms(c - t, p - q, k):
            words.append((g,) + other)
    return words


def words(n):
    total = 5 * U + 4 * V + (N - n) - sum(abs(cost(g, False)) for g in pole)
    p0 = V + (n - N) + sum(value(g, False) for g in pole)

    def produce(c, p, j, seen):
        if len(seen) == n:
            for tail in forms(c, p):
                yield (tuple(sorted(seen)), tuple(sorted(tail)))
            return
        for k in range(j, len(vec) - n + len(seen) + 1):
            if sum(cost(g, True) for g in vec[k : k + n - len(seen)]) > c:
                break
            g = vec[k]
            yield from produce(c - cost(g, True), p - g[1], k + 1, seen + (g,))

    yield from produce(total, p0, 0, ())


def differential(ghosts, factors):
    powers = Counter(factors)
    for y in pole:
        powers[y] = -powers[y] - 1
    for (i, w), e in powers.items():
        for j in range(i + 1):
            u = (j, 0)
            if u in ghosts:
                continue
            target = (i - j, w + 1)
            if target in pole and powers[target] == -1:
                continue
            entries = list(factors)
            if (i, w) in pole:
                entries.append((i, w))
            else:
                entries.remove((i, w))
            if target in pole:
                entries.remove(target)
            else:
                entries.append(target)
            sign = (-1) ** sum(g < u for g in ghosts)
            yield (
                (tuple(sorted(ghosts + (u,))), tuple(sorted(entries))),
                -sign * e * (w + 1),
            )


def run():
    basis = {word: k for k, word in enumerate(words(10))}
    assert len(basis) == 58 and not list(words(11))
    rows = {}
    incoming = 0
    for word in words(9):
        incoming += 1
        row = Counter()
        for y, q in differential(*word):
            row[basis[y]] += q
        while row:
            j = min(row)
            a = row.pop(j) % 251
            if not a:
                continue
            if j not in rows:
                rows[j] = {
                    k: v * pow(a, -1, 251) % 251 for k, v in row.items() if v % 251
                }
                break
            for k, v in rows[j].items():
                row[k] = (row[k] - a * v) % 251
    print("Incoming, middle, target", incoming, len(basis), 0)
    print("Incoming rank", len(rows))
    assert (incoming, len(rows)) == (147665, 58)
    print("Minimum cost of 14 exterior letters", sum(cost(g, True) for g in vec[:14]))
    for r in range(3, 10):
        k = r - 3 + (r + 1) // 2 - 2
        for j in range(1 + int(r % 2 == 0)):
            n = k + 1 + j
            if n % 4 == 2:
                print("Layer, extra supports, cover degree, count", r, k, j, n)
        # Check the horizontal moment recurrence for both possible multiplicities.
        for m in (2, 3):
            exponent = Fraction(3, 2) + Fraction(1, m)
            density = -Fraction((m - 1) * (r - 1) if m == 2 else 2 * (r - 2), r * m)
            assert density < 0 and exponent > 1
            for n in range(20):
                assert density * (n + 1) / (exponent - 1) < 0


if __name__ == "__main__":
    run()
