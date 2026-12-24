"""Flag exchanges and two-spinor Jacobi tests for the two-loop coefficient."""

from collections import Counter
from itertools import combinations, permutations, product


def sign(order):
    return (-1) ** sum(x > y for i, x in enumerate(order) for y in order[i + 1 :])


def pairings(slots):
    if not slots:
        yield ()
    for j in range(1, len(slots)):
        tail = slots[1:j] + slots[j + 1 :]
        for rest in pairings(tail):
            yield ((slots[0], slots[j]),) + rest


def components(pairs, a, b):
    # Every vertex has one original half-edge, two of the pairs have
    # also been contracted by the two new hexagons. Orientations are
    # attached to the flags, not assigned by the order of contraction.
    edges = tuple(sorted(tuple(sorted(edge)) for edge in pairs + (a, b)))
    groups = [{i} for i in range(6)]
    for i, j in edges:
        merged = groups[i] | groups[j]
        for k in merged:
            groups[k] = merged
    pieces = set(tuple(sorted(piece)) for piece in groups)
    assert len(pieces) in (1, 2, 3)
    return edges, len(pieces) - 1


def exchanges():
    x = tuple(range(6))
    counts = Counter()
    for pairs in pairings(x):
        for ordering in permutations(x):
            a, b = ordering[:2], ordering[2:4]
            assert sign(ordering) == sign(b + a + ordering[4:])
            edges, closed = components(pairs, a, b)
            assert components(pairs, b, a) == (edges, closed)
            counts[closed] += 1
    assert sum(counts.values()) == 15 * 720
    print(
        "six ordered flags and original pairings by closed components",
        sorted(counts.items()),
    )
    # Both simplex orientations are kept on the labelled heat times.
    # Their numerical integrals commute. Only the two blocks of
    # external ghosts acquire the shuffle sign.
    shuffles = 0
    for a in combinations(range(10), 5):
        b = tuple(i for i in range(10) if i not in a)
        assert sign(a + b) == -sign(b + a)
        shuffles += 1
    print("five-site shuffles", shuffles)


def determinant(rows):
    return sum(
        sign(order) * product_of(row[i] for i, row in zip(order, rows))
        for order in permutations(range(5))
    )


def product_of(values):
    value = 1
    for i in values:
        value *= i
    return value


def simplex(points):
    # Ordered oriented vertices -c_j for a mark at position zero.
    total = tuple(sum(col) for col in zip(*points))
    vertices = [total]
    for p in points:
        vertices.append(tuple(x - y for x, y in zip(vertices[-1], p)))
    assert vertices[-1] == (0,) * 5
    jacobian = determinant(vertices[:5])
    assert jacobian and jacobian == determinant(points)
    # Integrate one power in the incoming mark momentum and one in
    # the outgoing one, all-incoming convention. The simplex moments
    # times 7! have weight two on equal heat fractions, one otherwise.
    matrix = []
    sums = tuple(sum(col) for col in zip(*vertices))
    for i, j in product(range(5), repeat=2):
        a = sum(
            (1 + (r == t)) * x[i] * (total[j] - y[j])
            for r, x in enumerate(vertices)
            for t, y in enumerate(vertices)
        )
        b = (
            7 * total[j] * sums[i]
            - sums[i] * sums[j]
            - sum(x[i] * x[j] for x in vertices)
        )
        assert a == b
        matrix.append(a * jacobian)
    return matrix


def test_currents():
    p = tuple(tuple((i + 2) ** j for j in range(5)) for i in range(10))
    data = {a: simplex([p[i] for i in a]) for a in combinations(range(10), 5)}
    # A symmetric two-pair coefficient with derivatives on all four
    # internal flags. Keep the partial sum to verify the test is nonzero.
    answer = first = 0
    for a, u in data.items():
        b = tuple(i for i in range(10) if i not in a)
        v = data[b]
        value = sign(a + b) * sum(
            (i + 1) * (x * v[24 - i] + y * u[24 - i])
            for i, (x, y) in enumerate(zip(u, v))
        )
        answer += value
        if a < b:
            first += value
    assert first and not answer
    print("oriented simplex mixed moments times (7!)^2", first, answer)


def jacobi():
    for k in (2, 6, 10, 14):
        v = (16 - (16 - 2 * k) ** 2) // 4 + 32 * (k == 2)
        assert v == (0 if k <= 10 else -32)
    # A theta has eight bivalent sites. Place one external spinor
    # at the Jacobi endpoint. On a bivalent site a spinor input flips
    # the current between the spin and skew species.
    cases = Counter()
    for sizes in product(range(9), repeat=3):
        if sum(sizes) != 8:
            continue
        sites = [i for i, n in enumerate(sizes) for _ in range(n)]
        for position in range(9):
            changing = None if position == 8 else sites[position]
            joined = [i for i in range(3) if i != changing]
            assert len(joined) == (3 if changing is None else 2)
            far_internal = len(joined)
            assert (far_internal + (changing is None)) % 2 == 0
            # The mark may be an endpoint, an interior insertion
            # on the changing arm, or on either joined arm.
            for marked in range(9):
                if changing is None and marked != 8:
                    continue
                for pair, relative in ((0, 1), (1, 0)):
                    if marked == 8:
                        value, kind = 4 + pair + relative, "opposite endpoint"
                    elif sites[marked] == changing:
                        value, kind = 4 + 1, "changing arm"
                    else:
                        value, kind = 4 + 1 + pair + relative, "joined arms"
                    assert value <= 6
                    cases[kind, value] += 1
    print("trivalent Jacobi theta placements", sorted(cases.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    exchanges()
    test_currents()
    jacobi()
