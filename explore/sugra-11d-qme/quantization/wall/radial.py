"""The radial restriction of the seven-pair rotation test."""

from collections import Counter
from itertools import product
from sympy import Matrix


def partitions(n, bound=7):
    if not n:
        yield ()
    for v in range(1, min(n, bound) + 1):
        for rest in partitions(n - v, v):
            yield (v, *rest)


def matching_indices(seq):
    if not seq:
        yield ()
        return
    for i in range(1, len(seq)):
        for rest in matching_indices(seq[1:i] + seq[i + 1 :]):
            yield ((seq[0], seq[i]), *rest)


def representative(orbit):
    k = 0
    for a in orbit:
        for i in range(a):
            yield 2 * (k + i), 2 * (k + (i + 1) % a) + 1
        k += a


def orbit_type(matching):
    n = len(matching)
    comp = [1 << j for j in range(n)]
    for a, b in matching:
        u, v = a // 2, b // 2
        if comp[u] != comp[v]:
            joined = comp[u] | comp[v]
            for j in range(n):
                if joined & (1 << j):
                    comp[j] = joined
    return tuple(sorted((m.bit_count() for m in set(comp)), reverse=True))


def projection(shape):
    p = tuple(representative(shape))
    assert orbit_type(p) == shape
    indices = tuple(range(len(p)))
    row = Counter()
    for selected in indices:
        pairs = matching_indices(indices[:selected] + indices[selected + 1 :])
        for three in pairs:
            blocks = []
            for i, j in three:
                (a, b), (c, d) = p[i], p[j]
                blocks.append((((a, b), (c, d)), ((a, d), (b, c)), ((a, c), (b, d))))
            for choices in product(range(3), repeat=len(three)):
                new = [p[selected]]
                for v, block in zip(choices, blocks):
                    new.extend(block[v])
                row[orbit_type(new)] += (-1) ** (len(three) - choices.count(0))
    return row


if __name__ == "__main__":
    keys = list(partitions(7))
    mat = Matrix([[r[key] for key in keys] for r in map(projection, keys)])
    assert len(keys) == 15
    assert all(sum(mat.row(i)) == -105 for i in range(len(keys)))
    print("lengths of doubled cycles divided by two and radial rows")
    for label, row in zip(keys, mat.tolist()):
        print("".join(map(str, label)), *row)
    det = int(mat.det())
    assert det == -(2**37 * 3**18 * 5**6 * 7**5 * 19)
    assert mat.inv() * mat == Matrix.eye(15)
    print("determinant", det)
    print("Berkowitz determinant modulo 1009", int(mat.det(method="berkowitz")) % 1009)
    # Determine that the half-turn expansions have the required signs.
    terms = Counter()
    for assignment in product((0, 1), repeat=4):
        if sum(assignment) == 2:
            terms[tuple(i for i, a in enumerate(assignment) if a == assignment[0])] += (
                -1
            ) ** sum(assignment[2:])
    assert terms == {(0, 1): 2, (0, 2): -2, (0, 3): -2}
    print("rotation in two pairs", sorted(terms.items()))
