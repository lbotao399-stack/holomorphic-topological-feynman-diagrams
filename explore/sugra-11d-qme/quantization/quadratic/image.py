"""Taylor order restrictions and sign characters over the regular pencil."""

from itertools import combinations


def multiply(a, b):
    z = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i + j] += x * y
    return z


def add(*terms):
    z = [0] * max(map(len, terms))
    for p in terms:
        for i, x in enumerate(p):
            z[i] += x
    return z


def scale(c, p):
    return [c * x for x in p]


def characters():
    # Clear both the symmetric algebra and the Hamiltonian denominators.
    e = [1, 0, -2, 0, 1]
    for b in range(6):
        h = 5 - 2 * b
        delta = (-1) ** b
        p = [1]
        for i in range(5):
            p = multiply([1, 1 if i < b else -1], p)
        k = add(scale(2, e), multiply(p, [-2, 0, 1]))
        vectors = multiply([0, h, -1], e)
        forms = multiply([0, delta], multiply(add([-1, h], p), e))
        check = add(
            k,
            scale(-1, vectors),
            forms,
            [0] * 3 + scale(-delta, k),
            scale(-1, multiply([0, h, 3], p)),
        )
        assert not any(check)
    print("all six sign characters verified as rational functions")


def partitions(n, start=1):
    yield ()
    for step in range(start, n + 1):
        for p in partitions(n - step, step):
            yield (step + 2, *p)


def profiles():
    primitive = sorted(
        sum(s) for size in (1, 3) for s in combinations((3, 5, 7, 9), size)
    )
    total, kept = 0, 0
    t = 11
    for l in primitive:
        L = t + (3 - l) // 2
        top_a = t + (3 * l - 1) // 2
        top_q = 3 * t + (7 - l) // 2
        size = remaining = 0
        for p in partitions(top_a):
            size += 1
            a = top_a - sum(p) + 2 * len(p)
            q = top_q - sum(p) + len(p)
            if q < 5:
                continue
            assert 20 + 2 * l + q - a + len(p) == 2 * (t + 12)
            assert -10 + a + 3 * q + 4 * sum(p) - 5 * len(p) == 10 * t
            assert 2 * q - a + sum(p) == 5 * L
            if L % 2 and a + sum(j % 2 for j in p) < 5:
                continue
            if sum(max(0, j - L) for j in p) > a:
                continue
            if p and 2 * (max(p) - L) > a + q + len(p):
                continue
            remaining += 1
        print(l, size, remaining)
        total += size
        kept += remaining
    print("total", total, kept)


if __name__ == "__main__":
    characters()
    profiles()
