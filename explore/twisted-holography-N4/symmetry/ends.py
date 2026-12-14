"""Independent odd arguments on the two marked ends. Exact ordered-tail integrals."""

from functools import cache
from itertools import permutations, product
import json
from math import prod
from flint import fmpq_mat, fmpq_mpoly_ctx, fmpq

ctx = fmpq_mpoly_ctx.get(tuple("t" + str(i) for i in range(5)))
tails = ctx.gens()
one = ctx.constant(1)
axes = range(5)


@cache
def volume(e):
    return fmpq(1, prod(5 - i + sum(e[i:]) for i in axes))


def integral(f):
    return sum(c * volume(tuple(map(int, e))) for e, c in f.terms())


def determinant(rows):
    extended = {0: one}
    for r in rows:
        s = {}
        for i, c in enumerate(r):
            if not c:
                continue
            bit = 1 << i
            for j, v in extended.items():
                if j & bit:
                    continue
                a = j | bit
                t = c * v
                if (j >> i).bit_count() % 2:
                    t = -t
                s[a] = s[a] + t if a in s else t
        extended = s
    return extended.get((1 << len(rows)) - 1, 0 * one)


def polarized(p, left, right, waves, jets=((), ())):
    # Rows of p are covectors. Label order fixes the exterior signs.
    P = fmpq_mat(p)
    D = P.det()
    if not D:
        return fmpq(0)
    assert sum(map(len, waves)) == 1 + len(left) + len(right)
    inv = P.inv()
    end = [(k, -1) for k in left] + [(k, 1) for k in right]
    out = 0 * one
    for order in permutations(axes):
        pos = {i: j for j, i in enumerate(order)}
        T = [tails[pos[i]] for i in axes]
        Y = [sum(T[h] * p[h][k] for h in axes) for k in axes]
        rows = []
        for j, flags in enumerate(waves):
            for k in flags:
                before = [h for h in order[: pos[j]] if p[h][k]]
                M = Y[k] - sum(p[h][k] for h in before)
                row = [
                    int(k == a and s < 0)
                    + s * sum(inv[a, h] * p[h][k] for h in before)
                    + M * (s * inv[a, j])
                    for a, s in end
                ]
                row.append(
                    T[j] * Y[k]
                    - sum(tails[max(pos[j], pos[h])] * p[h][k] for h in axes)
                )
                rows.append(row)
        term = determinant(rows)
        for k in jets[0]:
            term *= Y[k]
        for k in jets[1]:
            term *= sum(row[k] for row in p) - Y[k]
        out -= term
    return D**2 * integral(out) / 2


def angular(left, right, flags, jets=((), ())):
    # Pair with exp(w_3). Positive normal order for scalar tangent waves.
    empty = [i for i in (0, 1) if (1 - i) not in flags[i]]
    assert all(
        i not in w and (i not in empty or 4 not in w) for i, w in enumerate(flags)
    )
    total = fmpq(0)
    for hs in product((0, 1), repeat=len(empty)):
        p = [[int(i == j) for j in axes] for i in range(4)]
        for i, h in zip(empty, hs):
            p[i][4] = h
        p.append([0, 0, -1, -1, -1 - sum(hs)])
        total += (-1) ** hs.count(0) * polarized(
            p, left, right, flags + ((0, 1),), jets
        )
    return total


FIXTURES = [
    ((), (0,), ((), (), (), ())),
    ((), (0, 3), ((3,), (), (), ())),
    ((), (0, 1, 2), ((), (2, 3), (), ())),
    ((), (0, 1, 2, 3), ((1,), (), (), (0, 2))),
    ((1,), (2,), ((), (2,), (), ())),
    ((2,), (0, 1), ((2,), (), (), (2,))),
    ((1,), (0, 2, 3), ((2, 3), (), (), (1,))),
    ((0,), (0, 1, 2, 3), ((1,), (0, 3), (), (2,))),
    ((0, 1), (2, 3), ((), (2, 3), (0,), ())),
    ((1, 4), (0, 1, 2), ((1, 2), (0,), (3,), ())),
    ((0, 1), (0, 1, 2, 3), ((1,), (0,), (3,), (1, 2))),
    ((0, 1, 3), (0, 2, 3), ((1, 3), (0, 2), (3,), ())),
    ((1, 2, 3), (0, 1, 2, 3), ((1, 2), (3,), (), (0, 1, 2))),
    ((0, 1, 2, 3), (0, 1, 2, 3), ((1, 2, 3), (0,), (3, 4), (2,))),
]


def table():
    answers = []
    for left, right, flags in FIXTURES:
        c = angular(left, right, flags)
        reverse = angular(right, left, flags)
        assert c and c == (-1) ** (len(left) * len(right)) * reverse
        answers.append(dict(left=left, right=right, fields=flags, half=str(c)))
    assert [(len(u["left"]), len(u["right"])) for u in answers] == [
        (a, b) for a in range(5) for b in range(max(1, a), 5)
    ]
    assert answers[0]["half"] == "1/24" and answers[-1]["half"] == "1/1728"
    return answers


if __name__ == "__main__":
    print(json.dumps(table(), indent=2))
