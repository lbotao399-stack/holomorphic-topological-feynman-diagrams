"""Necessary profiles in the one-step wall map at determinant order nine."""

from collections import Counter
from itertools import combinations, product


def roots():
    """Return the E8 roots as twice their Euclidean coordinates."""
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            vector = [0] * 8
            vector[i], vector[j] = a, b
            yield tuple(vector)
    for vector in product((-1, 1), repeat=8):
        if sum(vector) % 4 == 0:
            yield vector


def verify_frame():
    root_set = set(roots())
    assert len(root_set) == 240
    frame = [
        tuple(2 * (int(i == j) + sign * int(i == j + 1)) for i in range(8))
        for j in range(0, 8, 2)
        for sign in (1, -1)
    ]
    assert set(frame) <= root_set

    def weight(vector):
        values = [sum(a * b for a, b in zip(vector, root)) for root in frame]
        assert all(value % 4 == 0 for value in values)
        return tuple(value // 4 for value in values)

    weights = set(map(weight, root_set))
    assert len(weights) == len(root_set)
    lengths = Counter()
    supports = Counter()
    for vector in weights:
        support = tuple(i for i, entry in enumerate(vector) if entry)
        lengths[len(support)] += 1
        if len(support) == 1:
            assert abs(vector[support[0]]) == 2
        else:
            assert len(support) == 4 and max(map(abs, vector)) == 1
            supports[support] += 1
    assert lengths == {1: 16, 4: 224}
    assert len(supports) == 14 and set(supports.values()) == {16}
    print("roots", len(weights), "single", lengths[1], "supports", len(supports))
    print("dimensions", 8 * 3, "+", 14 * 16, "=", 248)


def shapes(total, slots, floor=0):
    if not slots:
        if not total:
            yield ()
        return
    for head in range(floor, total // slots + 1):
        for rest in shapes(total - head, slots - 1, head):
            yield (head,) + rest


def counts(total, slots):
    if slots == 1:
        yield (total,)
        return
    for head in range(total + 1):
        for rest in counts(total - head, slots - 1):
            yield (head,) + rest


def profiles(k):
    pure = set()
    paired = set()
    for x in range(7):
        q = 20 - x
        for active in range(1, 9):
            for shape in shapes(q, active, 2):
                if x and active == k and x + 3 <= 5:
                    pure.add((x, shape))
                for r in range(3):
                    if x and active <= k <= active + 2 - r and x - 1 + 2 * r <= 5:
                        pure.add((x, shape))
                for r in range(6 - x):
                    s = 5 - r
                    for length in shape:
                        new = length - 2 + s
                        if new != 1 and active - int(new == 0) == k:
                            pure.add((x, shape))
        for active in range(k - 4, 5):
            for outer_count in range(2 * active, q - 1):
                for outer in shapes(outer_count, active, 2):
                    for inner in shapes(q - 2 - outer_count, 4):
                        for r in range(6 - x):
                            for split in counts(5 - r, 4):
                                out = tuple(a + b for a, b in zip(inner, split))
                                if 1 not in out and active + 4 - out.count(0) == k:
                                    paired.add((x, outer, inner))
                                    break
    assert min(len(shape) for x, shape in pure) == k - 2
    assert min(len(outer) for x, outer, inner in paired) == k - 4
    assert max(x for x, shape in pure) == 6
    assert max(x for x, outer, inner in paired) == 5
    print("active output", k)
    print(
        "x | pure by active count",
        *range(k - 2, 9),
        "| paired by outside count",
        *range(k - 4, 5),
    )
    for x in range(7):
        first = Counter(len(shape) for h, shape in pure if h == x)
        second = Counter(len(outer) for h, outer, inner in paired if h == x)
        print(
            x,
            "|",
            *(first[a] for a in range(k - 2, 9)),
            "|",
            *(second[a] for a in range(k - 4, 5)),
        )
    print("profiles", len(pure), len(paired))


verify_frame()
for k in (8, 7):
    profiles(k)
