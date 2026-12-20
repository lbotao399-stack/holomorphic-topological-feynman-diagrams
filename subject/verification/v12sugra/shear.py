"""Length eleven. Explicit invariant tensors in the source of the shear action."""

from collections import Counter
from functools import cache
from itertools import permutations, product


def parity(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


PERMS = [(p, parity(p)) for p in permutations(range(3))]
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
COVECTORS = [(w, *(-x for x in v)) for w in (1, -1) for v in UNIT]
VECTORS = [tuple(-x for x in v) for v in COVECTORS]
ADJOINT = [(0, *(x - y for x, y in zip(v, u))) for v, u in product(UNIT, repeat=2)][1:]


def symmetric(basis, length, exterior=False):
    table = [Counter() for _ in range(length + 1)]
    table[0][(0, 0, 0, 0)] = 1
    for letter in basis:
        for k in range(length, 0, -1) if exterior else range(1, length + 1):
            for (w, x, y, z), v in table[k - 1].items():
                table[k][
                    w + letter[0], x + letter[1], y + letter[2], z + letter[3]
                ] += v
    return table


def tensor(left, right):
    terms = Counter()
    for (w, x, y, z), n in left.items():
        for (a, b, c, d), m in right.items():
            terms[w + a, x + b, y + c, z + d] += n * m
    return terms


U = symmetric(COVECTORS, 12)
E = symmetric(VECTORS, 6, True)
A = symmetric(ADJOINT, 6)


@cache
def multiplicity(u, c, a, d):
    if (a - u) % 3:
        return 0
    t = (a - u) // 3
    # GL3 Weyl determinant at the target det^t, then weight d minus d+2.
    rest = tensor(A[c], E[a])
    value = 0
    for perm, sgn in PERMS:
        diag = [t + i - perm[i] for i in range(3)]
        for (w, x, y, z), h in U[u].items():
            i, j, k = diag[0] - x, diag[1] - y, diag[2] - z
            value += sgn * h * (rest[d - w, i, j, k] - rest[d + 2 - w, i, j, k])
    assert value >= 0
    return value


@cache
def planar(n, r):
    if r < 0:
        return Counter()
    rows = Counter({(0, 0, 0): 1})
    for k in range(1, r + 1):
        for d in range(-k - 2, k + 3, 2):
            rows.update(
                {
                    (i + 1, s + k, w + d): f
                    for (i, s, w), f in rows.items()
                    if i < n and s + k <= r
                }
            )
    return Counter({w: f for (i, s, w), f in rows.items() if i == n and s == r})


def highest(n, r, j):
    if n == 0:
        return {int(j == 1): 1} if r == 0 else {}
    if j > 0:
        return {2: 1} if (n, r, j) == (1, 1, 1) else {}
    if r < max(n, 2 * n - 4):
        return {}
    if n == 1:
        return {3: 1} if r == 1 else {}
    num = planar(n, r).copy()
    for w, f in planar(n, r - 1).items():
        num[w + 1] -= f
        num[w - 1] -= f
    num.update(planar(n, r - 2))
    high = {
        d: num[d] - num[d + 2] for d in range(r + 2 * n + 1) if num[d] != num[d + 2]
    }
    assert all(f > 0 for f in high.values())
    return high


def possible():
    for m, b in [(11, b) for b in range(1, 5)] + [(12, 2)]:
        for n in range(m + 1):
            for c in range(m - n + 1):
                u = m - n - c
                for j in range(3):
                    for a in range(7):
                        if (18 - u + a) % 3:
                            continue
                        r = (18 - u + a) // 3 - j
                        if 2 * r + u + c + j - a != 15 - b:
                            continue
                        for d, h in highest(n, r, j).items():
                            value = multiplicity(u, c, a, d)
                            if value:
                                yield m, b, n, u, c, j, a, r, d, h, value


@cache
def cross(a, b):
    if a & b:
        return 0
    return (-1) ** sum(
        (b & ((1 << i) - 1)).bit_count() for i in range(7) if (a >> i) & 1
    )


def mul(a, b):
    ans = Counter()
    for i, v in a.items():
        for j, w in b.items():
            if not i & j:
                ans[i | j] += cross(i, j) * v * w
    return {i: v for i, v in ans.items() if v}


def add(seq):
    ans = Counter()
    for word in seq:
        ans.update(word)
    return {i: v for i, v in ans.items() if v}


def product_form(seq, factor=1):
    ans = {0: factor}
    for v in seq:
        ans = mul(ans, v)
    return ans


def determinant(rows):
    return add(product_form((rows[i][p[i]] for i in range(3)), s) for p, s in PERMS)


def matmul(lhs, rhs):
    return [
        [add(mul(x, y) for x, y in zip(row, col)) for col in zip(*rhs)] for row in lhs
    ]


def evaluate(x, matrix):
    assert sum(matrix[i][i] for i in range(3)) == 0
    # bit 0 is the auxiliary odd parameter, bits 1..6 the shear ghosts.
    a = [[{0: matrix[i][j]} for j in range(3)] for i in range(3)]
    for i, j, row in product(range(3), range(3), range(2)):
        for k in range(3):
            a[i][j][1 | (2 << (3 * row + k))] = (
                3 * (i == k) * x[row][j] - (i == j) * x[row][k]
            )
    theta = [[{2 << (3 + i): 1}, {2 << i: -1}] for i in range(3)]
    cov = [[{0: z} for z in row] for row in x]
    powers = [[[{0: int(i == j)} for j in range(3)] for i in range(3)]]
    for _ in range(4):
        powers.append(matmul(powers[-1], a))
    traces = [add(power[i][i] for i in range(3)) for power in powers]
    left = [matmul(cov, power) for power in powers]
    right = [list(zip(*matmul(power, theta))) for power in powers]
    pair = [matmul(row, theta) for row in left]

    @cache
    def triple(kind, powers, labels):
        data = left if kind == 1 else right
        return determinant([data[k][lab] for k, lab in zip(powers, labels)])

    def test(u, a, d, spec):
        # u,a are the source symmetric and exterior degrees. Pair the first
        # min(u,a) planar rows and columns. Contract the excess by epsilon_3.
        chain, extra, trace, joins = spec
        assert len(chain) == min(u, a) and len(extra) == abs(u - a)
        assert len(joins) * 2 + d == u + a
        terms = Counter()
        for bits in product((0, 1), repeat=len(joins)):
            labels = [0] * (u + a)
            for bit, (i, j) in zip(bits, joins):
                labels[i], labels[j] = bit, 1 - bit
            factors = [
                pair[k][labels[2 * i]][labels[2 * i + 1]] for i, k in enumerate(chain)
            ]
            if extra:
                factors.append(triple(1 if u > a else -1, extra, tuple(labels[-3:])))
            if trace:
                factors.append(traces[trace])
            terms.update(product_form(factors, (-1) ** sum(bits)))
        return [terms[i] for i in range(1, 128, 2)]

    return test


def reduce_row(row, pivots):
    p = 1009
    for i, y in enumerate(row):
        y %= p
        if not y:
            continue
        if i not in pivots:
            k = pow(y, -1, p)
            pivots[i] = [z * k % p for z in row]
            return (i, y)
        for j in range(i, len(row)):
            row[j] -= y * pivots[i][j]
    return None


TEST = evaluate(((2, -3, 1), (3, 2, -2)), ((4, -2, 1), (3, -1, 1), (5, 2, -3)))

WITNESSES = {
    (6, 2, 6, 2): [((0, 0, 0, 0, 1), (), 2, ((0, 6), (8, 4), (1, 3), (9, 7)))],
    (6, 1, 3, 3): [((1, 0), (0, 0, 1), 0, ((5, 2), (3, 6)))],
    (5, 2, 5, 2): [
        ((0, 0, 1, 0), (), 2, ((5, 7), (2, 0), (4, 6))),
        ((2, 0, 0, 1), (), 0, ((4, 0), (3, 2), (6, 1))),
        ((1, 1, 0, 1), (), 0, ((2, 0), (7, 3), (5, 6))),
    ],
    (5, 2, 5, 4): [((1, 0, 2, 0), (), 0, ((6, 3), (0, 5)))],
    (4, 2, 4, 4): [
        ((1, 2, 0), (), 0, ((4, 1),)),
        ((0, 2, 1), (), 0, ((3, 0),)),
        ((0, 2, 1), (), 0, ((2, 1),)),
    ],
    (3, 3, 6, 1): [((0, 2), (0, 2, 0), 0, ((5, 0), (6, 2), (4, 1)))],
    (3, 3, 6, 3): [((0, 1), (1, 0, 0), 2, ((4, 5), (3, 6)))],
}


def check():
    seen = set()
    for m, b, n, u, c, j, a, r, d, h, value in possible():
        assert (m, b, j) == (11, 1, 0)
        key = (u, c, a, d)
        assert key not in seen
        seen.add(key)
        pivots = {}
        minor = []
        for word in WITNESSES[key]:
            chain, extra, trace, joins = word
            assert sum(chain) + sum(extra) + trace == c + 1
            flat = [i for pair in joins for i in pair]
            assert (
                len(set(flat)) == len(flat) and min(flat) >= 0 and max(flat) < u + a - 2
            )
            row = TEST(u - 1, a - 1, d, word)
            reduced = reduce_row(row, pivots)
            assert reduced
            minor.append(reduced)
        assert len(pivots) == value
        print(
            f"n={n} u={u} c={c} a={a} r={r} planar degree={d} copies={h} rank={value}, pivots mod 1009 {minor}"
        )
    assert seen == set(WITNESSES)
    print("Length 11, b=1..4, and length 12, b=2, vanish on the orbit page.")


if __name__ == "__main__":
    check()
