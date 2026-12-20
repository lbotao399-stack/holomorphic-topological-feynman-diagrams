"""Four occupied traces on a common momentum plane. Check the primary tree lift."""

import json
import random
from fractions import Fraction as F
from itertools import chain, combinations, permutations
from math import prod

from flint import fmpz_mat

from project import HERE, sign


def det(vectors):
    return int(fmpz_mat(vectors).det())


def weight(pair, q, omit):
    return (-1) ** (omit + 1) * det([*pair, *(x for j, x in enumerate(q) if j != omit)])


def sew(pairs, q):
    """Two-open disk at the first pair, two extra pairs at the other vertex."""
    table = [[weight(pair, q, k) for k in range(4)] for pair in pairs]
    return -F(
        sum(
            prod(table[j][i] for j, i in enumerate(p))
            for p in permutations(range(4), 3)
        ),
        24,
    )


def polarized(pairs, q):
    total = 0
    for j in range(3):
        ids = [j] + [k for k in range(3) if k != j]
        order = [i for k in ids for i in (k, k + 3)]
        total += sign(order) * sew([pairs[k] for k in ids], q)
    return total


def trace(word):
    return int(
        all(e[1] == f[0] for e, f in zip(word, word[1:] + word[:1], strict=True))
    )


def symmetric(b):
    return F(sum(trace([b[i] for i in p]) for p in permutations(range(4))), 24)


def random_inputs():
    rng = random.Random(37397)

    def row():
        return tuple(rng.randint(-3, 3) for _ in range(5))

    for _ in range(60):
        x, y = row(), row()
        pairs = []
        factor = 1
        for _ in range(3):
            c = [rng.randint(-3, 3) for _ in range(4)]
            factor *= det([c[:2], c[2:]])
            pairs.append(
                [
                    tuple(a * i + b * j for i, j in zip(x, y, strict=True))
                    for a, b in (c[:2], c[2:])
                ]
            )
        q = [row(), row(), row()]
        expected = factor * det([x, y, *q]) ** 3
        q.append(tuple(-sum(col) for col in zip(*chain(*pairs, q), strict=True)))
        assert polarized(pairs, q) == 3 * expected
        yield expected


def main():
    ref = json.loads((HERE.parent / "ce/detector.json").read_text())
    bare = 6 * sum(F(g["value"][0]) for g in ref["graphs"])
    assert bare == F(1, 720)
    scale = -bare / 3
    n = sum(bool(x) for x in random_inputs())
    print(
        "planar inputs",
        60,
        "nonzero",
        n,
        "coefficient relative to the four-open disk",
        scale,
    )
    units = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    pairs = [units[:2]] * 3
    q = units[2:] + [(-3, -3, -1, -1, -1)]
    for last in [[(4, 4)] * 4, [(4, 5), (5, 6), (6, 7), (7, 4)]]:
        open_term = bare * symmetric(last)
        closed = scale * polarized(pairs, q) * symmetric(last)
        assert open_term + closed == 0
        print("fourth colour word", *last, open_term, closed)
    q = ref["sl8_cycle"]["momenta"][6:]
    cycle = [(i, i + 1) for i in range(4, 8)] + [(8, 4)]
    total = 0
    for i, j in combinations(range(5), 2):
        keep = [k for k in range(5) if k not in (i, j)]
        momenta = [tuple(a + b for a, b in zip(q[i], q[j], strict=True))] + [
            q[k] for k in keep
        ]
        for l, r in [(i, j), (j, i)]:
            if cycle[l][1] == cycle[r][0]:
                b = [(cycle[l][0], cycle[r][1])] + [cycle[k] for k in keep]
                total += (
                    (-1) ** (i + j)
                    * (1 if l == i else -1)
                    * scale
                    * polarized(pairs, momenta)
                    * symmetric(b)
                )
    assert total == -F(ref["sl8_cycle"]["value"])
    print("five-cycle variation", F(ref["sl8_cycle"]["value"]), total)


if __name__ == "__main__":
    main()
