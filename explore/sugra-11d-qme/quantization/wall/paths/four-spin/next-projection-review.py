"""Independent degree, trace, operator and cutoff checks. Run with Python 3."""

from itertools import product


def pure(h):
    q = 22 - h
    return [(q // 2 - 2 * r, r) for r in range(1, q // 4 + 1)] if h % 2 == 0 else []


def two(h):
    q = 20 - h
    return [
        (b, c, s, r)
        for b, c, s, r in product(range(11), range(2), range(11), range(6))
        if 3 * b + 5 * c + 2 * s + 4 * r == q and (b + c) % 2 == 1
    ]


def symbolic(q):
    for x in range(6):
        for b in range(11):
            for c in range(2):
                d = q - x - 3 * b - 5 * c
                if d >= 0 and d % 2 == 0:
                    yield x, b, c, d // 2


assert __debug__
five = {
    (1, 0, 6, 0),
    (1, 0, 4, 1),
    (1, 0, 2, 2),
    (1, 0, 0, 3),
    (0, 1, 5, 0),
    (0, 1, 3, 1),
}
assert five.issubset(set(two(5)))
assert two(6) == []
assert max(b + c for b, c, s, r in two(7)) == 3
nine = []
for h in range(6, 9):
    for s, r in pure(h):
        for gravity in range(3):
            h_out = h - 1 + 2 * gravity
            if h_out > 7:
                continue
            a = s + r + 2 - gravity
            assert a <= 9
            if a == 9:
                nine.append(("tree", h, h_out, s, r))
        for v in range(6):
            if h + v <= 7:
                assert s + r + 1 < 9
                if s:
                    assert s + r - 1 + (5 - v) // 2 < 9
for h, terms in [(5, five), (7, set(two(7)))]:
    for b, c, s, r in sorted(terms):
        for v in range(8 - h):
            a = s + r + (b + c + 5 - v) // 2
            assert a <= 9
            if a == 9:
                assert b == 1 and c == 0
                nine.append(("spin", h, h + v, s, r))
assert nine == [("tree", 6, 5, 6, 1), ("spin", 5, 5, 6, 0)]
print("nine-cycle inputs (kind, h, output h, s, r)", nine)
for j in range(9, 13):
    h = 24 - 2 * j
    assert h + 1 <= 7
    for a in range(j + 1):
        x, w = h + 2 * a, j - a
        m = x + w - 3
        assert m + w == 21 and 2 * m == 18 + x
        assert (m <= 12) == (x <= 6)
    print(
        "metric cycles, final vector count, outgoing, first power",
        j,
        h,
        h + 1,
        h + j - 3,
    )
for b, c, s, r in five:
    if r:
        assert 2 * (s + r + 1) + 1 <= 13
        if r == 1:
            assert 2 * s + 2 + 4 <= 14
for p, q in [(3, 3), (3, 5), (5, 5)]:
    s = (14 - p - q) // 2
    assert 2 * s + 2 + 5 <= 15 and 2 * (s + 3) + 1 <= 15
print("upper R bounds for skew cut, mixed cut, differentiated products", 13, 14, 15)
for q in range(17, 21):
    top = max(
        (2 * s + 2 * (x + b + c) - 7 for x, b, c, s in symbolic(q) if x + b + c >= 7),
        default=None,
    )
    assert top is None or top <= q - 4
    retained = [
        (b, c, s) for x, b, c, s in symbolic(q) if not x and 2 * s + b + c >= 17
    ]
    if q == 17:
        assert not retained
    print("q, maximum high L, ordered singleton-free (b,c,s)", q, top, retained)
print(
    "first and second theta bounds for s=6,5",
    [(s + (1 + 7) // 2, s + 3 + 1) for s in (6, 5)],
)
