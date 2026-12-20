"""Degree fourteen at weight fifteen. Import orbit.py from the uniqueness folder."""

from collections import Counter

import orbit


def contract(word):
    """Remove one symmetric shear and contract its dual exterior label."""
    out = Counter()
    for t in word:
        h = t - 15
        if h in range(6) and h in word:
            rest = list(word)
            rest.remove(h)
            rest.remove(t)
            sign = (-1) ** sum(15 <= k < t for k in word)
            out[4, tuple(rest)] += word.count(h) * sign
    return out


def normalized_shear(word):
    for (h, output), s in orbit.action(word).items():
        if h == 3:
            yield output, s


def test(u, c, a):
    highest = 3
    pivots = {}
    words = list(orbit.cols(u, c, a, highest))
    for word in words:
        col = orbit.action(word)
        col.update(contract(word))
        orbit.pivot(col, pivots)
    kernel = len(words) - sum(j < 3 for j, _ in pivots)
    shear = sum(j == 3 for j, _ in pivots)
    contraction = sum(j == 4 for j, _ in pivots)
    assert kernel == orbit.mix(u, c, a)[highest]
    assert shear == orbit.getrank(u, c, a, highest)
    row = (len(words), kernel, shear, contraction)
    print((u, c, a), row)
    return row


def verify_anticommutator():
    # For the normal factors, {shear, contraction} is the traceless
    # normal linear action on the other letters. Raising invariance
    # makes the joint kernel normal-special-linear invariant.
    for u, c, a in ((5, 1, 2), (4, 2, 1), (4, 1, 1)):
        pivots = {}
        for word in orbit.cols(u, c, a, 3):
            col = {k: v for k, v in orbit.action(word).items() if k[0] < 3}
            target = Counter()
            for y, s in normalized_shear(word):
                for (_, z), t in contract(y).items():
                    target[3, z] += s * t
            for (_, y), s in contract(word).items():
                for z, t in normalized_shear(y):
                    target[3, z] += s * t
            col.update({k: v for k, v in target.items() if v})
            orbit.pivot(col, pivots)
        assert all(i < 3 for i, _ in pivots)
    print("normal anticommutator vanishes on highest vectors")


def witness():
    from itertools import permutations

    source = Counter()
    target = Counter()
    for i, j, k in permutations(range(3)):
        sign = (-1) ** ((i > j) + (i > k) + (j > k))
        for l in range(3):
            # The last diagonal basis letter equals minus the two others.
            matrices = [(6 + 3 * l + k, 1)] if (l, k) != (2, 2) else [(6, -1), (10, -1)]
            for h, mult in matrices:
                for q in range(3):
                    word = [i, j + 3, l, h, q, 18 + q]
                    target[tuple(sorted(word))] += sign * mult
                    for p in range(3):
                        source[tuple(sorted([*word, p, 15 + p]))] += sign * mult
    for cochain in (source, target):
        check = Counter()
        for word, v in cochain.items():
            for output, c in orbit.action(word).items():
                check[output] += c * v
        assert not any(check.values())
    out = Counter()
    for word, v in source.items():
        for (_, y), s in contract(word).items():
            out[y] += v * s
    assert any(target.values()) and out == Counter(
        {y: 6 * v for y, v in target.items()}
    )
    print("explicit normal highest vector contraction", 6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(
        "(u,c,a) (weight-space dimension, highest multiplicity, shear rank, contraction gain)"
    )
    assert test(4, 2, 1) == (303, 2, 1, 0)
    assert test(5, 1, 2) == (318, 2, 0, 1)
    assert test(3, 2, 0) == (27, 0, 0, 0)
    assert test(4, 1, 1) == (84, 1, 0, 0)
    verify_anticommutator()
    witness()
    absolute = orbit.plane(4, 5)
    balanced = orbit.bal(4, 5)
    for character in (absolute, balanced):
        assert character[3, 0, 0] - character[5, 0, 0] == 1
    print("planar highest weight 3 at (4,5) before and after balancing 1 1")
