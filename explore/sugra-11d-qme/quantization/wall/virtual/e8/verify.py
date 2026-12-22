"""The single Lie-bracket lift of the E8 virtual nine-pair test."""

import os
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from io import StringIO
from itertools import combinations, permutations, product
from math import lcm, prod
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
e = np.eye(8, dtype=np.int64)
alpha = e[6] + e[7]
roots = np.vstack(
    [
        2 * (e[i] + s * e[j]) * u
        for i, j in combinations(range(8), 2)
        for s, u in product((-1, 1), repeat=2)
    ]
    + [r for r in product((-1, 1), repeat=8) if prod(r) == 1]
)
r7 = roots[roots @ alpha == 0]


def char(n, ts):
    d = len(ts)
    c = [1]
    for j in range(1, d + 1):
        u = sum((-1) ** (k - 1) * c[j - k] * ts[k - 1] for k in range(1, j + 1))
        assert u % j == 0
        c.append(u // j)
    x = [d, *ts]
    for i in range(d + 1, 2 * n + 1):
        x.append(sum((-1) ** (k - 1) * c[k] * x[i - k] for k in range(1, d + 1)))
    tr = [(x[k] ** 2 + x[2 * k]) // 2 for k in range(n + 1)]
    y = [1]
    for j in range(1, n + 1):
        v = sum(y[j - k] * tr[k] for k in range(1, j + 1))
        assert v % j == 0
        y.append(v // j)
    return y, tr


def moments8():
    perms = np.array([t for t in permutations(range(8))])
    pi4 = list(permutations(range(4)))
    fix = np.array(
        [
            tuple(i + 4 * s for i in x) + tuple(i + 4 * (1 - s) for i in y)
            for x, y, s in product(pi4, pi4, [0, 1])
        ]
    )
    invfix = np.argsort(fix, axis=1)
    B = {tuple(map(int, u)) for u in perms}
    pp = []
    count = []
    while B:
        q = np.array(next(iter(B)))
        orbit = invfix[np.arange(len(fix))[:, None], q[fix]]
        keys = set(map(tuple, orbit))
        pp.append(q)
        count.append(len(keys))
        B -= keys
    assert sum(count) == 40320
    rho = np.array(
        [np.diag(v) for v in product((-1, 1), repeat=8) if prod(v) == 1], dtype=np.int64
    )
    comp = e[np.array(pp)]
    spin = 4 * e - np.ones_like(e)
    t = 4 * e - 2 * np.kron(np.eye(2, dtype=np.int64), np.ones((4, 4), dtype=np.int64))
    out = Counter()
    for g, z in zip([4 * e, spin, t], [1, 64, 70]):
        a = (comp[:, None] @ rho[None] @ g).reshape(-1, 8, 8)
        b = a.copy()
        vals = []
        for j in range(1, 9):
            tr = np.trace(b, axis1=-2, axis2=-1)
            assert (tr % 4 == 0).all()
            vals.append(tr // 4)
            c = b @ a
            assert (c % 4 == 0).all()
            b = c // 4
        for k, y in zip(np.stack(vals, axis=-1), np.repeat(count, len(rho))):
            out[tuple(map(int, k))] += int(y * z)
    return out


def dimension():
    data = moments8()
    order = sum(data.values())
    assert order == 696729600
    values = [(char(9, x), m) for x, m in data.items()]
    scalar = sum(y[9] * m for (y, tr), m in values)
    covariant = sum(y[8] * tr[1] * m for (y, tr), m in values)
    assert (scalar, covariant) == (121 * order, 381 * order)
    print("W(E8) order", order)
    print(
        "Cartan covariants",
        covariant // order,
        "symmetric",
        scalar // order,
        "difference",
        (covariant - scalar) // order,
    )
    return (covariant - scalar) // order


def lines(v):
    return np.array([x for x in v if x[np.where(x)[0][0]] > 0], dtype=np.int64)


r = lines(r7)
u = lines(roots[roots @ alpha == 2] - alpha)
B = np.vstack([r, u])
assert len(r) == 63 and len(u) == 28 and (B @ alpha == 0).all()
mats = []
for h in lines(roots):
    if h @ alpha < 0:
        h = -h
    if np.all(h == 2 * alpha):
        g = 4 * e
    elif h @ alpha == 2:
        g = 4 * e - np.outer(h - 2 * alpha, h - 2 * alpha)
    else:
        s = roots[(roots @ alpha == 2) & (roots @ h == 4)][0]
        g = (
            (4 * e - np.outer(h - s, h - s))
            @ (4 * e - np.outer(s - 2 * alpha, s - 2 * alpha))
            // 4
        )
    assert np.array_equal(g @ alpha, 2 * h) and np.array_equal(g @ g.T, 16 * e)
    mats.append(g)
P = 8 * e - 4 * np.outer(alpha, alpha)
proj = [P @ g.T // 4 for g in mats]
assert len(mats) == 120


def write(f, data):
    print(*np.asarray(data).reshape(-1).tolist(), file=f)


def digit_sum(n):
    return sum(int(i) for i in str(n))


def directions():
    f = StringIO()
    write(f, B)
    write(f, proj)
    write(f, np.array([g @ alpha for g in mats]))
    degree = []
    for i, s in enumerate((here / "moments.txt").read_text().splitlines()):
        t, x, y, z = map(int, s.split())
        if t == -4:
            assert 0 <= x < i and 0 <= y < i and z == 0
            d = degree[x] + degree[y]
        elif t == -1:
            assert y == z == 0
            d = x
        else:
            assert t in [-3, -2, 2] and min(x, y, z) >= 0
            if t < 0:
                assert y == z == 0
            d = digit_sum(x) + digit_sum(y) + digit_sum(z)
            assert "0" not in "".join(str(k) for k in [x, y, z] if k)
        if t == 2:
            assert d >= 5
        if t in (-2, -3):
            assert d >= 3
        assert 1 <= d <= 8
        degree.append(d)
        print(t, x, y, z, d, file=f)
    assert Counter(degree) == {1: 1, 2: 2, 3: 4, 4: 8, 5: 16, 6: 36, 7: 77, 8: 174}
    assert sorted(degree) == degree
    return f.getvalue()


def rank(rows):
    basis = {}
    for row in np.array(rows, dtype=np.int64):
        while row.any():
            j = int(np.nonzero(row)[0][0])
            if j in basis:
                row = (row - row[j] * basis[j]) % 1009
            else:
                basis[j] = (row * pow(int(row[j]), -1, 1009)) % 1009
                break
    return len(basis)


def check(result):
    weights = {}
    for line in (here / "weights.txt").read_text().splitlines():
        i, q = line.split()
        i = int(i)
        assert i not in weights and 144 <= i < 318
        weights[i] = Fraction(q)
    scale = lcm(*(v.denominator for v in weights.values()))
    coeff = [int(scale * weights.get(i, 0)) for i in range(144, 318)]
    tests = []
    for line in result.splitlines():
        values = list(map(int, line.split()))
        assert len(values) == 562
        assert sum(x * y for x, y in zip(coeff, values)) == scale * values[174]
        tests.append(values[175:])
        assert all(0 <= x < 1009 for x in tests[-1])
        assert [x % 1009 for x in values[:174]] == tests[-1][144:318]
    assert len(tests) == 275
    ranks = rank(tests)
    assert ranks == dimension()
    print("antisymmetric derivative rank", ranks, "modulo 1009")
    print(
        "exact rational identities", len(tests), "with", len(weights), "specified terms"
    )


def run():
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "moments"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-O3",
                "-std=c++17",
                here / "moments.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        out = subprocess.run(
            [exe], input=directions(), text=True, stdout=subprocess.PIPE, check=True
        )
        check(out.stdout)


if __name__ == "__main__":
    run()
