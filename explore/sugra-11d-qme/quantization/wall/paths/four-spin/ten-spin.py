"""Determinant ten with a source, then the saturated symbol at level fifteen."""

from itertools import product

assert __debug__


def page(t, h):
    q = t - 2 - h
    for x, b, c in product(range(6), range(11), range(2)):
        left = q - x - 3 * b - 5 * c
        if left >= 0 and left % 2 == 0:
            s = left // 2
            m = x + b + c
            assert q - (2 * s + m) == 2 * b + 4 * c
            yield m, x, b, c, s


def high(t, start, end, ordered):
    for h in range(start, end + 1):
        for m, x, b, c, s in page(t, h):
            for order in range(m - 6):
                if not ordered and (m - order) % 2 == 0:
                    continue
                L = 2 * s + m + order
                if L < 15:
                    continue
                if not ordered and s + h + bool(order) < 5 and bool(x) + b + c + s < 10:
                    continue
                yield h, m, order, x, b, c, s, L


def equality(t, start, end):
    for h in range(start, end + 1):
        for m, x, b, c, s in page(t, h):
            order = 15 - 2 * s - m
            if order < 0 or m - order >= 7 or (m - order) % 2 == 0:
                continue
            for v in range(6):
                if 2 * s + m + 5 - v < 20:
                    continue
                assert order == v == 0
                if b + c:
                    continue
                assert m == x and x in (1, 3, 5)
                assert m - 2 < 7 and (m - 1) + 1 + 2 * s == 15
                assert t - 1 - h == 2 + 2 * s + x - 1
                if x > 1:
                    assert 2 * (s + 1) + x - 2 == 15
                yield h, x, s


def singletons():
    # Test the Koszul anticommutator on all exterior monomials
    # with a total of at most five singleton and momentum labels.
    from collections import Counter

    def act(poly, dual):
        y = Counter()
        for (bits, powers), n in poly.items():
            for i in range(5):
                if bool(bits & (1 << i)) != dual:
                    continue
                p = list(powers)
                coef = 1 if dual else p[i]
                if coef:
                    sign = (-1) ** ((bits & ((1 << i) - 1)).bit_count())
                    p[i] += 1 if dual else -1
                    y[bits ^ (1 << i), tuple(p)] += n * sign * coef
        return {a: b for a, b in y.items() if b}

    cases = 0
    for bits in range(32):
        for powers in product(range(6), repeat=5):
            n = bits.bit_count() + sum(powers)
            if not 1 <= n <= 5:
                continue
            z = {(bits, powers): 1}
            A = Counter(act(act(z, False), True))
            A.update(act(act(z, True), False))
            assert {a: b for a, b in A.items() if b} == {(bits, powers): n}
            cases += 1
    print("singleton anticommutator", cases)


def source():
    for b, c, s, r in [(1, 0, 4, 1), (0, 1, 3, 1), (1, 0, 2, 2), (1, 0, 0, 3)]:
        assert 3 * b + 5 * c + 2 * s + 4 * r == 15
        assert 2 * (s + r + 1) + 1 <= 13
        if r == 1:
            assert 2 * s + 2 + 4 <= 14
    for s, h in [(4, 4), (3, 4), (3, 6), (2, 6)]:
        for v in range(int(h == 4), 8 - h):
            assert 2 * s + 2 + 5 - v <= 14
            assert 2 * (s + (6 - v) // 2) + 1 <= 14
    for s, p in [(5, 3), (4, 5)]:
        assert 2 * s + p == 13
        assert s + 4 <= 9 and s + 3 + 1 <= 9
        assert s + 3 < 8 or p == 3
        assert 2 * (s + 2) + 1 <= 15
    assert 2 * 4 + 2 + 3 == 13
    print("free operator rows (assigned, skew, remaining vectors, outgoing)")
    for i in (5, 6, 7):
        q = 23 - i
        v = 27 - 20 - i
        assert 0 <= v <= 2 and i + v + 1 == 8
        print(i, q, v, v + 1)


def run():
    source()
    aux = list(high(26, 5, 8, True))
    assert aux == [(5, 7, 0, 5, 2, 0, 4, 15)]
    print("ordered high h m order x b c s L", aux)
    real = [row for row in high(25, 0, 7, False) if row[-1] > 15]
    assert len(real) == 5 and max(row[0] for row in real) == 2
    assert all(row[6] and bool(row[3]) + row[4] + row[5] + row[2] <= 5 for row in real)
    print("actual high above 15 h m order x b c s L")
    print(*real, sep="\n")
    for t, start, stop in [(25, 5, 8), (24, 0, 7)]:
        last = list(equality(t, start, stop))
        assert last == [(t - 17, x, (15 - x) // 2) for x in (1, 3, 5)]
        print("last", t, "h x s", last)
        terms = []
        for h in range(start, stop + 1):
            for m, x, b, c, s in page(t, h):
                if x or 2 * s + m <= 15 or m % 2 == 0:
                    continue
                terms.append((h, b, c, s))
        assert terms == ([] if t == 25 else [(1, 0, 1, 8), (1, 1, 0, 9), (3, 1, 0, 8)])
        print("higher exterior", t, "h b c s", terms)
    singletons()


if __name__ == "__main__":
    run()
