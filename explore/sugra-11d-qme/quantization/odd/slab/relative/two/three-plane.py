"""A determinant obstruction to detection by two third-direction slots."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from random import Random

from flint import fmpz_mat, nmod_mat

lim = (8, 7, 6, 3, 2)


def parts(n, h, minj=0, cap=20):
    if not h:
        if not n:
            yield ()
        return
    for i in range(minj, min(n // h, cap) + 1):
        for tail in parts(n - i, h - 1, i, cap):
            yield (i,) + tail


@cache
def blocks(n, h):
    weights = {s for x in parts(n, 5) for s in permutations(x)}
    values = [Counter() for i in range(h + 1)]
    values[0][(0, 0, 0, 0, 0)] = 1
    for w in sorted(weights):
        for i in range(h):
            for v, d in values[i].items():
                a = tuple(x + y for x, y in zip(v, w))
                if all(x <= c for x, c in zip(a, lim)):
                    values[i + 1][a] += d
    return values[h]


@cache
def rec(x, target):
    if not x:
        return int(not any(target))
    i = x[-1]
    m = x.count(i)
    if len(x) == m:
        return blocks(i, m)[target]
    res = 0
    for w, c in blocks(i, m).items():
        if all(j <= k for j, k in zip(w, target)):
            res += c * rec(x[:-m], tuple(k - j for j, k in zip(w, target)))
    return res


def dim(x):
    v = 0
    for p in permutations(range(5)):
        t = tuple(i - j for i, j in zip(lim, p))
        if min(t) < 0:
            continue
        s = (-1) ** sum(j > i for k, i in enumerate(p) for j in p[:k])
        v += s * rec(x, t)
    return v


def parity(p):
    return (-1) ** sum(i > j for l, j in enumerate(p) for i in p[:l])


def basis():
    out = []
    for j in range(3):
        for i in range(3):
            if i == j == 2:
                continue
            v = fmpz_mat(3, 3)
            v[i, j] = 1
            if i == j:
                v[2, 2] = -1
            out.append(v)
    return out


def coords(v):
    assert sum(v[i, i] for i in range(3)) == 0
    return [v[i, j] for j in range(3) for i in range(3) if i != 2 or j != 2]


def top():
    b = basis()
    tr = {}
    for k in [3, 5]:
        for s in combinations(range(8), k):

            def expand(s=s):
                for p in permutations(s):
                    v = prod(
                        (b[i] for i in p),
                        start=fmpz_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
                    )
                    yield parity(p) * sum(v[i, i] for i in range(3))

            tr[s] = sum(expand())
    return sum(
        parity(s + t) * tr[s] * tr[t]
        for s in combinations(range(8), 3)
        for t in [tuple(i for i in range(8) if i not in s)]
    )


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def randomcase(seed, marks):
    r = Random(seed)

    def choose():
        return r.randrange(-2, 3)

    q = []
    x = []
    for i in range(9):
        w = [1, choose(), choose(), choose(), choose()]
        v = [-w[2], 0, 1, 0, 0] if i in marks else [-w[1], 1, 0, 0, 0]
        q.append(w)
        x.append(v)
    return q, x


def transverse():
    # On each of eight fixed two-dimensional transverse spaces choose
    # coordinates along (1,0,-x), (0,1,-y). Six vectors lie in a common plane.
    rng = Random(8 * 10000 + 251)
    q = [(rng.randrange(251), rng.randrange(251)) for _ in axes]
    rows = []
    for slots in combinations(axes, 2):
        for _ in range(16):
            s, t, u = [rng.randrange(251) for _ in range(3)]
            v = [1]
            for i, (x, y) in enumerate(q):
                a, b = t - y * u, x * u - s
                if i in slots:
                    a, b = rng.randrange(251), rng.randrange(251)
                v = [c * d % 251 for c in v for d in (a, b)]
            rows.append(v)
    rank = nmod_mat(rows, 251).rank()
    print("plane evaluations", len(rows), "columns", len(rows[0]), "rank", rank)
    assert rank == 255


patterns = {
    "11112244": [(241, 248, 194, 196)],
    "11112334": [(244, 248, 161, 194)],
    "11122234": [(233, 248, 194, 148), (241, 218, 140, 224)],
    "11122333": [(186, 236, 193, 112), (122, 248, 193, 164)],
    "11222224": [(186, 244, 133, 200), (233, 206, 148, 176)],
    "11222233": [
        (110, 188, 193, 208),
        (93, 206, 176, 224),
        (213, 242, 76, 168),
        (214, 220, 161, 104),
        (117, 174, 200, 208),
    ],
    "12222223": [(179, 236, 26, 196), (206, 206, 49, 176)],
    "22222222": [(31, 31, 224, 224)],
}
probes = [
    ("111111244", 136607499, (2, 7, 8)),
    ("111112234", 168229744, (0, 2, 6)),
    ("111112333", 152319113, (5, 6, 8)),
    ("111122224", 109830014, (0, 1, 7)),
    ("111122233", 143928801, (0, 1, 2)),
    ("111222223", 72744419, (1, 3, 5)),
    ("112222222", 120892649, (5, 6, 8)),
    ("111112234", 118918817, (1, 2, 3)),
    ("111112333", 57910195, (2, 7, 8)),
    ("111122224", 105837327, (0, 4, 5)),
    ("111222223", 236585908, (3, 5, 7)),
    ("112222222", 175016558, (0, 5, 6)),
    ("111122233", 184207856, (5, 6, 7)),
    ("111222223", 253047353, (4, 5, 6)),
    ("112222222", 68872270, (3, 4, 6)),
    ("111122233", 159686554, (3, 4, 7)),
]
axes = tuple(range(8))


def mask(v):
    return sum(1 << i for i in v)


def orbit(x, v):
    groups = [tuple(i for i in axes if x[i] == j) for j in sorted(set(x))]
    out = Counter()
    for blocks in product(*(permutations(g) for g in groups)):
        w = sum(blocks, ())
        a, b, c, d = r = [tuple(w[t] for t in row) for row in v]
        out[tuple(sorted((mask(a), mask(b))) + sorted((mask(c), mask(d))))] += prod(
            parity(row) for row in r
        )
    return tuple(sorted((w, m) for w, m in out.items() if m))


def area(q):
    @cache
    def D(m):
        return int(fmpz_mat([q[i][: m.bit_count()] for i in axes if m >> i & 1]).det())

    return D


def ev(cols, q):
    d = area(q)
    return [sum(t * d(a) * d(b) * d(c) * d(u) for (a, b, c, u), t in f) for f in cols]


def basis_columns():
    output = {}
    for x in parts(16, 8, 1, 4):
        word = "".join(map(str, x))
        count = dim(x)
        print("excess", word, "dimension", count)
        assert count == len(patterns.get(word, []))
        if not count:
            continue
        columns = []
        for masks in patterns[word]:
            v = [tuple(i for i in axes if m >> i & 1) for m in masks]
            assert list(map(len, v)) == [5, 5, 3, 3]
            assert tuple(sum(i in w for w in v) for i in axes) == x
            columns.append(orbit(x, v))
        output[x] = columns
    assert sum(map(len, output.values())) == 16
    return output


@cache
def interpolation(t, k):
    # 720 times the coefficient of z^k in the t-th Lagrange polynomial.
    poly = [1]
    den = 1
    for j in range(7):
        if j == t:
            continue
        den *= t - j
        poly = [a - j * b for a, b in zip([0] + poly, poly + [0], strict=True)]
    assert 720 % den == 0
    return poly[k] * (720 // den)


def bracket(g, q, x, bank):
    res = [0] * sum(len(v) for v in bank.values())
    for i, j in combinations(range(9), 2):
        rem = [k for k in range(9) if k not in (i, j)]
        spec = [g[i] + g[j]] + [g[t] for t in rem]
        order = sorted(range(8), key=spec.__getitem__)
        key = tuple(spec[t] for t in order)
        if key not in bank:
            continue
        start = sum(len(v) for k, v in bank.items() if k < key)
        cols = bank[key]
        for z in range(7):
            w = [[a * z + b for a, b in zip(q[i], q[j])]] + [q[t] for t in rem]
            y = [
                [
                    a * dot(q[j], x[i]) - z * b * dot(q[i], x[j])
                    for a, b in zip(x[j], x[i])
                ]
            ] + [x[t] for t in rem]
            m = fmpz_mat(
                [
                    coords(
                        fmpz_mat([[b[u] * a[v] for v in range(3)] for u in range(3)])
                    )
                    for a, b in zip(w, y)
                ]
            )
            det = int(m.det())
            if not det:
                continue
            factor = det * interpolation(z, g[i] + 1) * (-1) ** (i + j)
            for k, value in enumerate(ev(cols, [w[t] for t in order])):
                res[start + k] = res[start + k] + factor * value
    assert all(v % 720 == 0 for v in res)
    return [v // 720 for v in res]


def run():
    transverse()
    c = top()
    print("alternating traces", c)
    assert c == -360
    bank = basis_columns()
    rows = []
    for word, seed, marks in probes:
        g = tuple(map(int, word))
        assert sum(g) == 16 and len(g) == 9 and min(g) > 0
        assert len(set(marks)) == 3 and set(marks) <= set(range(9))
        q, x = randomcase(seed, marks)
        assert all(dot(a, b) == 0 for a, b in zip(q, x, strict=True))
        row = bracket(g, q, x, bank)
        rows.append(row)
        print(word, seed, "".join(map(str, marks)), *(v % 17 for v in row))
    assert len(rows) == 16
    det = fmpz_mat(rows).det()
    assert (det % 17, det % 251) == (13, 72)
    assert (c**16 * det % 17, c**16 * det % 251) == (13, 167)
    print("determinant mod 17", det % 17, "with trace factors", c**16 * det % 17)
    print("determinant mod 251", det % 251, "with trace factors", c**16 * det % 251)


if __name__ == "__main__":
    run()
