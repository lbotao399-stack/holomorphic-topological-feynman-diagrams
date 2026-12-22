"""Independent commuting columns for the even eighteen-letter types."""

from functools import cache
from itertools import permutations, product, combinations
from math import prod, comb
import numpy as np

P = 1009


def roots():
    out = []
    for i, j in combinations(range(8), 2):
        for x, y in product((-2, 2), repeat=2):
            row = [0] * 8
            row[i] = x
            row[j] = y
            out.append(row)
    out.extend(v for v in product((-1, 1), repeat=8) if prod(v) == 1)
    return np.array(out, dtype=np.int64)


R = roots()
pair = R @ R.T // 4
norm = pair**2 + np.maximum(-pair, 0) @ np.maximum(pair, 0)


def power(values, j):
    w = 1
    for i in range(j):
        w = (w * values) % P
    return w


def test(sample):
    values = np.array(
        [
            [pow(103 + 29 * sample + z * 17 + j, 17, P) for z in range(8)]
            for j in range(3)
        ]
    )
    X = (values @ R.T) % P
    a, b = X[:2]
    det = (np.outer(a, b) - np.outer(b, a)) % P
    m4 = power(det, 4)
    T66 = int((norm * power(det, 6)).sum()) % P
    dist = []
    for i in range(4):
        dist.append((comb(3, i) * power(a, 3 - i) * power(b, i)) % P)
    T104 = []
    for k in range(7):
        val = (
            sum(np.outer(dist[i], dist[k - i]) for i in range(4) if 0 <= k - i <= 3) % P
        )
        T104.append(int((pair * m4 * val).sum()) * pow(comb(6, k), -1, P) % P)

    def get(word):
        if word[0] == 6:
            return T66
        if word[0] == 10:
            return T104[word[1]]
        return (
            int(
                (
                    power(X[0], word[1]) * power(X[1], word[2]) * power(X[2], word[3])
                ).sum()
            )
            % P
        )

    return cache(get)


def col(sh, perm, kind):
    groups = []
    for j in range(sh[0]):
        h = sum(x > j for x in sh)
        groups.append(
            [
                (p, (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :]))
                for p in permutations(range(h))
            ]
        )
    c = {}
    for items in product(*groups):
        orig = [x for word, _ in items for x in word]
        sign = prod(s for _, s in items)
        letters = [orig[i] for i in perm]
        factors = []
        for width in kind:
            w = letters[:width]
            letters = letters[width:]

            factors.append((width, w.count(0), w.count(1), w.count(2)))
        if letters:
            assert len(letters) in (12, 14) and len(sh) == 2
            a = 6 if len(letters) == 12 else 4
            sign *= prod(letters[2 * i + 1] - letters[2 * i] for i in range(a))
            factors.append((6 if a == 6 else 10, sum(letters[2 * a :])))
        if sign:
            key = tuple(sorted(factors))
            c[key] = c.get(key, 0) + sign
    return {k: x for k, x in c.items() if x}


kinds = [
    [2] * 9,
    [8] + [2] * 5,
    [12] + [2] * 3,
    [14] + [2] * 2,
    [2] * 3,
    [2] * 2,
    [8, 8, 2],
]


def insert(piv, v):
    for i in range(len(v)):
        x = v[i]
        if not x:
            continue
        if i not in piv:
            piv[i] = (v * pow(int(x), -1, P)) % P
            return True
        v = (v - x * piv[i]) % P
    return False


def verify(filename, expected):
    samples = [test(s) for s in range(14)]
    pivots = {}
    for row in filename.read_text().splitlines():
        name, group, num, *columns = row.split()
        shape = tuple(int(x, 36) for x in name)
        k = int(group)
        assert len(columns) == int(num) == expected.pop((shape, k))
        piv = pivots.setdefault(shape, {})
        for record in columns:
            perm = [int(x, 36) for x in record]
            assert sorted(perm) == list(range(18))
            c = col(shape, perm, kinds[k])
            a = np.array(
                [
                    sum(z * prod(get(h) for h in item) for item, z in c.items()) % P
                    for get in samples
                ]
            )
            assert insert(piv, a)
    assert not expected
    for shape, piv in sorted(pivots.items(), reverse=True):
        print("Cartan", shape, "rank", len(piv))
