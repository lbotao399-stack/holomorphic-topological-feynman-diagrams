"""Five separating invariants for the E8 eight-gauge Ward equation."""

import json
import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, lcm, prod
from pathlib import Path

import numpy as np
import sympy as sp

TYPE_I = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TYPE_I))
import open_theta as ot

DATA = json.loads((TYPE_I / "open_theta.json").read_text())
PERMS = np.asarray(list(permutations(range(8))), dtype=np.int64)
SIGNS = np.asarray([ot.parity(p) for p in PERMS.tolist()], dtype=np.int64)
SOURCE = [
    ((2, 2, 3), (0, 1, 2, 4, 5), (0, 2, 3, 4, 6)),
    ((3, 4), (0, 1, 2, 3, 5), (0, 1, 2, 4, 6)),
    ((7,), (0, 1, 2, 3, 5), (0, 1, 3, 4, 6)),
]
EXTRA = [
    ((2, 6), (0, 1, 2, 3, 6), (2, 3, 4, 5, 7)),
    ((8,), (0, 1, 2, 3, 6), (0, 1, 4, 5, 7)),
]
TESTS = [((2, 2, 4), 0), ((4, 4), 0), ((8,), 0), ((2, 6), 0), ((8,), 1)]
WAVES = [
    [
        [2, 1, 2, -2, -1],
        [-1, -2, -2, -2, -2],
        [2, 0, -2, 0, 0],
        [0, -2, 2, -1, -2],
        [-2, -2, 1, -1, 0],
        [0, 1, 0, 0, -2],
        [-1, 1, -1, -2, -2],
        [0, 3, 0, 8, 9],
    ],
    [
        [-1, 2, 0, -1, 2],
        [-2, -1, 0, -2, -1],
        [2, 1, 1, -1, 2],
        [1, -2, 2, -1, -1],
        [2, -2, -1, -1, -1],
        [-1, 2, -2, 0, 1],
        [-1, 1, -2, -2, 2],
        [0, -1, 2, 8, -4],
    ],
    [
        [0, 1, 0, -2, -2],
        [0, -1, -1, 1, 2],
        [2, 0, 2, 1, 2],
        [2, -2, 1, 1, 2],
        [-2, 2, -2, -2, -1],
        [1, 2, -2, 1, -2],
        [2, -2, -1, 0, -1],
        [-2, 2, -2, -1, 2],
        [-3, -2, 5, 1, -2],
    ],
]


@cache
def determinants(j):
    p = WAVES[j]
    assert all(sum(row) == 0 for row in zip(*p))
    table = np.zeros((len(p),) * 5, dtype=np.int64)
    for slots in combinations(range(len(p)), 5):
        d = ot.det([p[k] for k in slots])
        for w in permutations(slots):
            table[w] = ot.parity(w) * d
    assert abs(table).max() < 10000
    return table


def minor(j, w):
    return determinants(j)[tuple(PERMS[:, i] for i in w)]


def dot(*arrays):
    return sum(prod(map(int, v)) for v in zip(*arrays))


@cache
def kinematic(j, shape):
    g = ot.geometric(shape)
    scale = lcm(*(c.denominator for c in g.values()))
    assert sum(abs(int(c * scale)) for c in g.values()) * 10000**2 < 2**60
    v = np.zeros(len(PERMS), dtype=np.int64)
    for (a, b), c in g.items():
        v += int(c * scale) * minor(j, a) * minor(j, b)
    return v * SIGNS, scale


def normalword(blocks):
    t = 0
    w = []
    for n in blocks:
        for i in range(n):
            w.append((t + i, t + (i + 1) % n))
        t += n
    assert t in (8, 9)
    return w


ROTATIONS = [(0, 0), *combinations(range(16), 2)]
INDEX = {b: i for i, b in enumerate(ROTATIONS)}


def rotation(i, j):
    return INDEX[i, j] if i < j else -INDEX[j, i] if i > j else 0


def bracket_table():
    states = np.zeros((len(ROTATIONS), len(ROTATIONS)), dtype=np.int64)
    for x, y in permutations(range(1, len(ROTATIONS)), 2):
        i, j = ROTATIONS[x]
        k, l = ROTATIONS[y]
        states[x, y] = (
            int(j == k) * rotation(i, l)
            - int(j == l) * rotation(i, k)
            - int(i == k) * rotation(j, l)
            + int(i == l) * rotation(j, k)
        )
    return states


COMM = bracket_table()


def comm(u, v):
    return np.sign(u) * np.sign(v) * COMM[abs(u), abs(v)]


def pair(u, v):
    return -2 * np.sign(u) * np.sign(v) * (abs(u) == abs(v))


def tree(t):
    v = t[-1]
    for u in t[-2:0:-1]:
        v = comm(u, v)
    return pair(t[0], v)


def forest(lengths, x):
    value = 1
    pos = 0
    for length in lengths:
        value = value * tree(x[pos : pos + length])
        pos += length
    return value


def direct_ce(blocks, j):
    """No cancellation or repeated-slot optimization in this comparison."""
    x = [rotation(*u) for u in normalword(blocks)]
    if len(x) == 8:
        perms = np.array(list(permutations(range(7))), dtype=np.int64)
        signs = np.array([ot.parity(row) for row in perms.tolist()])
        tests = SOURCE
    else:
        perms, signs, tests = PERMS, SIGNS, EXTRA
    det = determinants(j)
    out = [0] * len(tests)
    for i, k in combinations(range(len(x)), 2):
        c = comm(x[i], x[k])
        if not c:
            continue
        rest = [r for r in range(len(x)) if r not in (i, k)]
        row = np.array([c, *(x[t] for t in rest)])[perms.T]
        u = np.array([i, *rest])[perms.T]
        v = np.array([k, *rest])[perms.T]

        def merged(w, u=u, v=v, i=i):
            a = u[list(w)]
            b = v[list(w)]
            return det[tuple(a)] + np.any(a == i, axis=0) * det[tuple(b)]

        for r, (lengths, a, b) in enumerate(tests):
            out[r] += (-1) ** (i + k) * dot(
                signs, forest(lengths, row), merged(a), merged(b)
            )
    return out


def evaluations(blocks, j):
    x = np.array([rotation(*u) for u in normalword(blocks)])[PERMS.T]
    values = []
    # In the CE differential, undifferentiated terms cancel by invariance.
    # For the mixed derivatives, append the new slot last: common sign -.
    for lengths, a, b in SOURCE:
        total = 0
        for i in set(a) & set(b):
            w = x[:7].copy()
            w[i] = comm(x[i], x[7])
            y = tuple(7 if r == i else r for r in b)
            total -= dot(SIGNS, minor(j, a), minor(j, y), forest(lengths, w))
        values.append(total)
    assert values == direct_ce(blocks, j)
    for lengths, a, b in EXTRA:
        values.append(dot(SIGNS, minor(j, a), minor(j, b), forest(lengths, x)))
    colour = tree(x[5::-1]) * pair(x[6], x[7])
    w = sum(t * minor(j, (0, 5, 6, 7, i)) for i, t in zip((1, 2, 3), (3, 2, 1)))
    mixed = dot(SIGNS, minor(j, (0, 1, 2, 3, 4)), w, colour)
    return values, mixed


def literal_spin(ext, assignment, L, P, Q):
    # Direct trace over gamma words on the 120 basis rotations. No Fierz sum.
    x = [ext[i] for i in assignment]

    def act(i):
        for e in L:
            i = int(comm(rotation(*x[e]), i))
            if i == 0:
                break
        return i

    total = 0
    for k in range(1, len(ROTATIONS)):
        s = act(k)
        if not s:
            continue
        word = [
            ROTATIONS[k],
            *(x[i] for i in Q),
            ROTATIONS[abs(s)],
            *(x[i] for i in P[::-1]),
        ]
        letters = [v for pair in word for v in pair]
        assert all(letters.count(i) % 2 == 0 for i in set(letters))
        # Unlike ot.parity on distinct permutations, compare strictly.
        gamma = (-1) ** sum(i > j for i, j in combinations(letters, 2))
        total += gamma * (1 if s > 0 else -1)
    return (-1) ** len(Q) * 2 ** (len(L) + 1) * total


@cache
def spin(blocks, shape):
    # Returns 32 times the spin weight, including the Wick sign.
    arcs = ot.theta(shape).interior
    ext = normalword(blocks)
    masks = np.array([(1 << i) ^ (1 << j) for i, j in ext], dtype=np.int64)
    degrees = np.array([i.bit_count() for i in range(256)], dtype=np.int64)
    part = 0
    paths = [tuple(i - 1 for i in arcs[c]) for c in "ABC"]
    for r in range(3):
        L, P, Q = paths[r], paths[(r + 1) % 3], paths[(r + 2) % 3]
        contribution = 0
        for bits in product((0, 1), repeat=len(L)):
            left = tuple(i for i, b in zip(L, bits) if not b)[::-1]
            right = tuple(i for i, b in zip(L, bits) if b)
            pre = Q + left
            full = pre + right + P[::-1]
            grade = degrees[np.bitwise_xor.reduce(masks[PERMS[:, pre]], axis=1)]
            seq = PERMS[:, full]
            inv = np.zeros(len(PERMS), dtype=np.int64)
            for a, b in combinations(range(8), 2):
                i, j = seq[:, a], seq[:, b]
                inv += (i > j) & (degrees[masks[i] & masks[j]] == 1)
            contribution += (
                (-1) ** (len(Q) + len(right))
                * (16 - (16 - 2 * grade) ** 2)
                * (1 - 2 * (inv % 2))
            )
        support = np.flatnonzero(contribution)
        for index in [0, 13081, *support[:1], *support[-1:]]:
            assert contribution[index] == literal_spin(ext, PERMS[index], L, P, Q)
        part += contribution
    assert abs(part).max() <= 3 * 16 * 240
    return ot.sign_of_wick(shape) * part


def orthogonal(blocks, j, shape):
    # Consecutive simple cycles give trace 1, a reversed two-cycle gives 2.
    p = WAVES[j]
    rows = DATA["".join(map(str, shape))]
    det = {}
    for a, b in combinations(range(7), 2):
        r = tuple(i for i in range(7) if i not in (a, b))
        det[(a, b)] = ot.parity((*r, a, b)) * ot.det([p[i] for i in r])
    return 2 ** blocks.count(2) * sum(
        F(c) * 16 ** row["rank"] * det[tuple(a)] * det[tuple(b)]
        for row in rows
        if tuple(row["lengths"]) == blocks
        for a, b, c in row["terms"]
    )


def theta(blocks, j):
    result = []
    for shape in ot.SHAPES:
        v, scale = kinematic(j, shape)
        sym = 2 * prod(factorial(shape.count(k)) for k in set(shape))
        term = F(dot(v, spin(blocks, shape)), scale * sym * 32)
        result.append(orthogonal(blocks, j, shape) + term)
    return result


def main():
    rows = []
    rhs = []
    for blocks, j in TESTS:
        row, m = evaluations(blocks, j)
        th = theta(blocks, j)
        print("blocks", blocks, "waves", j, "columns", *row)
        print("theta", *th, "sum", sum(th), "diagonal mixed", -F(m, 23040))
        rows.append(row)
        rhs.append(sum(th) - F(m, 23040))
    matrix = sp.Matrix(rows)
    print("determinant", matrix.det())
    assert matrix.det() == 85815628963652419848155588198400
    expected = [
        -sp.Rational(1, 9216),
        -sp.Rational(5, 995328),
        sp.Rational(41, 2488320),
        0,
        0,
    ]
    assert matrix * sp.Matrix(expected) == sp.Matrix(rhs)
    print("solution", *expected)
    outgoing = sp.Matrix([direct_ce(k, 2) for k in [(2, 7), (9,)]])
    assert outgoing == sp.diag(-5875968, -5530112)
    print("outgoing evaluations", outgoing)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
