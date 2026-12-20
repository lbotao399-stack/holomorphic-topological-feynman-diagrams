"""Exact periodic sort, Bruhat subexpressions and tied parabolics."""

from collections import Counter
from math import gcd


def entry(window, i):
    size = len(window)
    return window[i % size] + size * (i // size)


def inverse(window):
    size = len(window)
    result = [None] * size
    for i, x in enumerate(window):
        result[x % size] = i - size * (x // size)
    assert all(entry(window, y) == j for j, y in enumerate(result))
    return tuple(result)


def sorted_inverse(size, q):
    # One representative for each input residue has key in [0,q).
    period = sorted((i % q, i - size * (i // q)) for i in range(size))
    initial = tuple(x for _, x in period)
    shift = sum(i // q for i in range(size))
    window = tuple(entry(initial, i + shift) for i in range(size))
    assert sum(window) == size * (size - 1) // 2
    return window


def key(size, q, i):
    return i % size + q * (i // size)


def swap_output(window, s):
    size = len(window)
    return tuple(x + (x % size == s) - ((x - 1) % size == s) for x in window)


def swap_input(window, s):
    size = len(window)
    out = list(window)
    out[s] = entry(window, s + 1)
    out[(s + 1) % size] = window[s] - size * ((s + 1) // size)
    return tuple(out)


def sort_word(size, q):
    window = tuple(range(size))
    word = []
    while True:
        for i, x in enumerate(window):
            if key(size, q, x) > key(size, q, entry(window, i + 1)):
                word.append(i)
                window = swap_input(window, i)
                break
        else:
            assert window == sorted_inverse(size, q)
            return word


def common_simple(window, ties):
    # Strip both kinds of descent by actual adjacent swaps.
    size = len(window)
    while True:
        for i in range(size - 1):
            if window[i] > window[i + 1]:
                window = swap_input(window, i)
                break
        else:
            inv = inverse(window)
            for i in ties:
                if inv[i] > entry(inv, i + 1):
                    window = swap_output(window, i)
                    break
            else:
                break
    return any(
        window[i] % size in ties and window[i] + 1 == window[i + 1]
        for i in range(size - 1)
    )


def exhaust(size, other):
    q = (size + other) // gcd(size, other)
    word = sort_word(size, q)
    sorted_window = sorted_inverse(size, q)
    u = inverse(sorted_window)
    sorted_keys = [key(size, q, x) for x in sorted_window]
    ties = {
        i
        for i in range(size)
        if sorted_keys[i] == sorted_keys[(i + 1) % size] + q * ((i + 1) // size)
    }
    subwords = {tuple(range(size))}
    for s in word:
        subwords |= {swap_output(v, s) for v in subwords}
    subwords.remove(u)
    full_sum = sum(range(size))
    full_square = sum(i * i for i in range(size))
    maximum = -1
    stripped = 0
    for index, v in enumerate(sorted(subwords)):
        labels = [sorted_keys[x % size] + q * (x // size) for x in v]
        assert sum(labels) == full_sum
        square = sum(x * x for x in labels)
        maximum = max(maximum, square)
        assert square < full_square
        assert len(set(labels)) < size
        if size <= 7 or index % 113 == 0:
            assert common_simple(v, ties)
            stripped += 1
    print(
        f"N={size} M={other} q={q} length={len(word)} lower={len(subwords)} "
        f"min-square-drop={full_square - maximum} stripped={stripped}"
    )
    return len(subwords), stripped


def verify(size, other, counts):
    g = gcd(size, other)
    n = size // g
    q = (size + other) // g
    window = sorted_inverse(size, q)
    u = inverse(window)
    keys = [key(size, q, x) for x in window]
    ties = set()
    for i in range(size):
        x = entry(window, i)
        y = entry(window, i + 1)
        assert (keys[i], x) < (key(size, q, y), y)
        if keys[i] == key(size, q, y):
            ties.add(i)
    assert all(u[i] < u[i + 1] for i in range(size - 1))
    # First descents exchange a pair of positions in distinct input rows.
    length = 0
    for i in range(size):
        for j in range(i):
            for step in range(1, 1 + (i - j) // q):
                inverted = u[i] > u[j] + step * size
                assert inverted == (i - j > step * q)
                if inverted:
                    diff = ((j + step * q) ** 2 + (i - step * q) ** 2) - (i * i + j * j)
                    assert diff == -2 * step * q * (i - j - step * q) < 0
                    length += 1
    assert length == sum((size - h) * ((h - 1) // q) for h in range(1, size))
    # Finite left sort in w_-; tied letters across the period matter too.
    positions = sorted(range(size), key=lambda i: (-keys[i], i))
    axes = [0] * size
    for axis, i in enumerate(positions):
        axes[i] = axis
    assert all(axes[i] < axes[(i + 1) % size] for i in ties)
    for highest in (0, 1):
        values = []
        for i in positions:
            j, r = divmod(window[i], size)
            weight = (size - 1 - 2 * r) + 2 * highest * ((r == 0) - (r == size - 1))
            value = q * (weight - 2 * j * n) - n * (size - 1 - 2 * keys[i])
            assert value == q * weight - n * (size - 1 - 2 * r)
            values.append(value)
        # Pairings are encoded in units of 1/(2q).
        for i, x in enumerate(values):
            assert all(x <= y or (x - y) % (2 * q) for y in values[i + 1 :])
    counts["rank pairs"] += 1
    counts["nonintegral pairs"] += int(n > 1)
    counts["first descents"] += length
    counts["maximum length"] = max(counts["maximum length"], length)
    counts["maximum common divisor"] = max(counts["maximum common divisor"], g)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    counts = Counter()
    for pair in ((6, 6), (7, 7), (8, 8), (8, 16), (9, 18), (12, 18)):
        lower, stripped = exhaust(*pair)
        counts["lower elements"] += lower
        counts["double-coset decompositions"] += stripped
    for size in range(2, 65):
        for other in range(size, 97):
            q = (size + other) // gcd(size, other)
            if 2 * q + 2 <= size:
                verify(size, other, counts)
    for label, total in sorted(counts.items()):
        print(label, total)
