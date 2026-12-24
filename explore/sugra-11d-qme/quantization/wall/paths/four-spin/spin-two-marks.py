"""Exact finite tests for the two marked blocks in spin-two-marks.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial


def rank(rows):
    pivots = {}
    for row in rows:
        row = {key: Fraction(v) for key, v in row.items() if v}
        while row:
            first = min(row)
            if first not in pivots:
                pivots[first] = {i: v / row[first] for i, v in row.items()}
                break
            scale = row[first]
            for i, v in pivots[first].items():
                row[i] = row.get(i, 0) - scale * v
                if not row[i]:
                    del row[i]
    return len(pivots)


def two_lines(left, right):
    """Generate (new cycles, open paths) for the core, keeping empty loops."""
    if min(left, right) >= 1:
        yield 0, 2
    for short, long in ((left, right), (right, left)):
        if short != 1 and long > 0:
            yield int(short > 0), 1
    if left + right >= 1:
        yield 0, 1
    if left != 1 and right != 1:
        yield int(left > 0) + int(right > 0), 0
    if left + right != 1:
        yield int(left + right > 0), 0


def outer_actions(count, a, m, loss=0):
    if count == 0:
        yield a, m, loss
    else:
        yield from outer_actions(count - 1, a, m + 1, loss)
        if m:
            yield from outer_actions(count - 1, a, m, loss + 1)
            yield from outer_actions(count - 1, a + 1, m - 1, loss)
        if m >= 2:
            yield from outer_actions(count - 1, a, m - 1, loss + 2)


def check_bounds():
    counts = Counter()
    for j in (2, 4):
        for g in range(5):
            for e in range(g + 1):
                size = j + g - e
                for left in range(size + 1):
                    right = size - left
                    for a, m in two_lines(left, right):
                        core = 2 * a + m
                        assert core <= min(size, 4) and m <= 2
                        if core == size and m:
                            assert size <= 3
                        for cycles, paths, loss in outer_actions(e, a, m):
                            R = 14 - j + 2 * cycles + paths
                            assert R == 14 - j + core + e - loss
                            assert R <= 14 + g and paths <= 6
                            if paths == 6:
                                assert g == e == 4 and cycles == 0 and m == 2
                                if j == 2:
                                    assert left == right == 1
                                else:
                                    assert min(left, right) == 1 or left == right == 2
                                    # Odd lengths give a triple, even lengths vanish.
                            if R < 17:
                                counts["below"] += 1
                                continue
                            assert e >= j - 1 and loss <= 1
                            if R == 18:
                                assert g == 4 and e >= j and not loss and core == size
                                counts["top"] += 1
                                continue
                            if loss:
                                assert g == 4 and e >= j
                                # On a path at most one action is lost.
                                if m:
                                    assert e >= 3
                                # A nonzero merged pair uses the single extra jet.
                                if e == 2:
                                    assert j == 2 and a == 2 and not m
                                counts["outside loss"] += 1
                            else:
                                if e == 1:
                                    assert j == 2 and a == 2 and not m
                                counts["outside full"] += 1
    print("maximal spectator counts, ordered cuts and arrows", sorted(counts.items()))
    # The single-chain case allows arbitrary length on each index line.
    for left, right in product(range(30), repeat=2):
        for a, m in two_lines(left, right):
            for e in range(5):
                for c, p, _ in outer_actions(e, a, m):
                    assert 8 + 2 * c + p <= 16
                    if p == 6:
                        assert c == 0


def phase():
    # For any mark derivative order, check the scalar transport phase moment
    # integral t^n (1_{t>u} + u - 1) dt as a polynomial in u.
    tested = 0
    for n in range(5):
        moment = Counter()
        moment[0] += Fraction(1, n + 1)
        moment[n + 1] -= Fraction(1, n + 1)
        moment[1] += Fraction(1, n + 1)
        moment[0] -= Fraction(1, n + 1)
        if n == 0:
            assert not any(moment.values())
        if n == 1:
            assert moment == Counter({1: Fraction(1, 2), 2: Fraction(-1, 2)})
        # Integrate against u^k independently on the two ordered triangles.
        for k in range(6):
            expanded = sum(v / (d + k + 1) for d, v in moment.items())
            by_parts = Fraction(1, (k + 1) * (n + k + 2)) - Fraction(
                1, (n + 1) * (k + 1) * (k + 2)
            )
            assert expanded == by_parts
            tested += 1
    print("transport phase moments", tested)


def sign(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


def symbols():
    z = range(5)
    tests = 0
    # At least one momentum is a determinant slot. The others can be arbitrary.
    for first, second in permutations(z, 2):
        for k in z:
            homotopy = Counter()
            shift = Counter()
            for order in permutations(z):
                i, j = order[first], order[second]
                rest = tuple(order[n] for n in z if n not in (first, second))
                homotopy[(tuple(sorted((i, j))), rest)] += sign(order)
                shift[(tuple(sorted((i, j, k))), rest)] += sign(order)
            assert not any(homotopy.values()) and not any(shift.values())
            tests += 1
    # Reverse on a two-generator product C_i C_j z_k has no symmetric shift.
    for (i, j), k in product(combinations(z, 2), z):
        tensor = Counter()
        for outside, first, eps in ((j, i, 1), (i, j, -1)):
            tensor[tuple(sorted((outside, first, k)))] += eps
        assert not any(tensor.values())
        tests += 1
    # In the Weyl commutator an order drop of 2 from a quadratic leaves
    # only k=2 on a gauge symbol and k=3 on a transport symbol.
    for momentum in (0, 1):
        arrows = []
        for k in range(6):
            for i in range(k + 1):
                # i momentum derivatives on the background linear/constant symbol
                if i <= momentum and k - i <= 2 and momentum + 2 - k == 0:
                    c = Fraction((-1) ** i * comb(k, i), 2**k * factorial(k))
                    if momentum:
                        c *= 1 - (-1) ** k
                    if c:
                        arrows.append((k, i, k - i))
        assert arrows == [(2 + momentum, momentum, 2)]
        tests += 1
    print("alternation, hook and Weyl arrows", tests)


def open_paths():
    # Expand in the graded free associative algebra on odd jets F_i.
    z = range(5)
    pairs = list(combinations_with_replacement(z, 2))
    two = [Counter(((i, j), (j, i))) for i, j in pairs]
    three = {}
    for i, (j, k) in product(z, pairs):
        row = Counter(((i, j, k), (i, k, j)))
        row.subtract(((j, k, i), (k, j, i)))
        three[(i, j, k)] = row
    classes = {}
    for key, row in three.items():
        group = tuple(sorted(key))
        classes.setdefault(group, []).append((row, 1 if key[1] == key[2] else 2))
    hooks = []
    for rows in classes.values():
        total = Counter()
        for row, weight in rows:
            for _ in range(weight):
                total.update(row)
        assert not any(total.values())
        for row, _ in rows[1:]:
            diff = row.copy()
            diff.subtract(rows[0][0])
            hooks.append(diff)
    assert (len(two), rank(two)) == (15, 15)
    assert (len(three), len(classes), rank(three.values())) == (75, 35, 40)
    assert len(hooks) == rank(hooks) == 40
    print("second jets", len(two), rank(two))
    print(
        "mixed words, symmetric cube, rank, hook rank",
        len(three),
        len(classes),
        rank(three.values()),
        rank(hooks),
    )


if __name__ == "__main__":
    check_bounds()
    phase()
    symbols()
    open_paths()
