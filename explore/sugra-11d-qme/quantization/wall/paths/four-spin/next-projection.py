"""The order-ten two-spinor symbol counts in the eleven-metric projection."""

from itertools import product

assert __debug__


def words(total, cutoff):
    for x, b, c, h in product(range(6), range(11), range(2), range(cutoff + 1)):
        rest = total - 2 - h - x - 3 * b - 5 * c
        if rest >= 0 and rest % 2 == 0:
            yield h, x + b + c, x, b, c, rest // 2


def main():
    for r in range(1, 4):
        s = 12 - 2 * r
        maximum = max((s - i, s - i, i, i, 0)[5 - r] for i in range(s // 2 + 1))
        assert maximum < 10 - r
        print("Darboux r s maximum required", r, s, maximum, 10 - r)
    print("High error h m l x b c s L")
    count = 0
    for h, m, x, b, c, s in sorted(words(25, 5)):
        for order in range(m - 7, -1, -2):
            level = 2 * s + m + order
            if level < 17:
                continue
            if s + h + bool(order) < 5 and bool(x) + b + c + s < 10:
                continue
            assert s > 0 and h <= 2 and bool(x) + b + c + order <= 5
            count += 1
            print(h, m, order, x, b, c, s, level)
    assert count == 5
    print("Reduced h b c s L")
    reduced = []
    for h, m, x, b, c, s in sorted(words(24, 5)):
        if not x and m % 2 and 2 * s + m >= 17:
            reduced.append((h, b, c, s))
            print(h, b, c, s, 2 * s + m)
    assert reduced == [(1, 0, 1, 8), (1, 1, 0, 9), (3, 1, 0, 8)]
    print("Ordered source h b c s L")
    ordered = []
    for h, m, x, b, c, s in sorted(words(25, 6)):
        if h >= 4 and not x and 2 * s + m >= 17:
            ordered.append((h, b, c, s))
            print(h, b, c, s, 2 * s + m)
    assert ordered == [(4, 1, 0, 8), (5, 0, 0, 9)]
    for h, m, x, b, c, s in words(26, 6):
        if h >= 4:
            for order in range(m - 6):
                assert 2 * s + m + order < 17
    print("No ordered high error through six")


if __name__ == "__main__":
    main()
