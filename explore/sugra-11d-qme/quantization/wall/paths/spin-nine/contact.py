"""The two metric projections of the first derivative at determinant nine."""

from itertools import product


def darboux():
    for r in range(1, 6):
        s = 11 - 2 * r
        row = max((s - j, s - j, j, j, 0)[5 - r] for j in range(s // 2 + 1))
        assert row < 9 - r
        yield r, s, row, 9 - r


def cuts():
    for h, r in product(range(2, 23, 2), range(1, 6)):
        s = (22 - h) // 2 - 2 * r
        if s < 0 or (h, s, r) == (2, 8, 1):
            continue
        same = s + r + 1 if r == 1 else 0
        different = s + r - 1 if r <= 2 else 0
        if max(same, different) >= 9:
            yield h, s, r, same, different


def words(total):
    for x, b, c in product(range(6), range(11), range(2)):
        m = x + b + c
        n = total - 2 - x - 3 * b - 5 * c
        for r in range(n // 4 + 1):
            for s in range((n - 4 * r) // 2 + 1):
                h = n - 4 * r - 2 * s
                yield h, m, x, b, c, s, r


def high_error():
    for h, m, x, b, c, s, r in words(23):
        for order in range(m - 7, -1, -2):
            if 2 * (s + r) + m + order < 15:
                continue
            width = bool(x) + b + c + s + r
            strips = s + r + h + bool(order)
            if strips < 5 and width < 9:
                continue
            marks = bool(x) + b + c + order
            assert s and not r and h <= 2 and marks < 9
            yield h, m, order, x, b, c, s, r, marks


def reduced():
    for h, m, x, b, c, s, r in words(22):
        if not x and m % 2 and 2 * (s + r) + m >= 15:
            assert m < 7
            yield h, b, c, s, r


def saturated():
    for h, m, x, b, c, s, r in words(22):
        order = 13 - 2 * (s + r) - m
        if order < 0 or m - order >= 7:
            continue
        if s + r + (m + 5) // 2 < 9:
            continue
        assert order == 0 and m % 2
        if not (r or b or c):
            assert x in (1, 3, 5) and h == 7
            yield h, x, s


if __name__ == "__main__":
    for title, rows in (
        ("Darboux: r s maximum required", darboux()),
        ("Skew cut: h s r same different", cuts()),
        ("High error: h m l x b c s r marks", high_error()),
        ("Reduced L>=15: h b c s r", reduced()),
        ("Final L=13: h x s", saturated()),
    ):
        print(title)
        for row in sorted(rows):
            print(*row)
