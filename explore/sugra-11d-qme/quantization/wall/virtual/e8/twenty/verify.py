"""Twenty-letter split for nine exceptional cyclic pairs."""

import os
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from io import StringIO
from itertools import combinations, combinations_with_replacement, permutations, product
from math import lcm, prod
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent


def triples():
    e = np.eye(9, dtype=np.int64).reshape(3, 3, 3, 3)
    g = np.stack(
        [e[i, j] for i, j in permutations(range(3), 2)]
        + [e[i, i] - e[i + 1, i + 1] for i in range(2)]
    )
    dual = np.stack(
        [e[j, i] for i, j in permutations(range(3), 2)]
        + [sum(e[k, k] for k in range(i + 1)) for i in range(2)]
    )
    br = g[:, None] @ g[None] - g[None] @ g[:, None]
    c = np.einsum("ijkl,mlk->ijm", br, dual, optimize=True)
    assert np.array_equal(np.einsum("ijm,mkl->ijkl", c, g), br)

    def sign(seq):
        return (-1) ** sum(x > y for x, y in combinations(seq, 2))

    labels = list(combinations(range(8), 3))
    D = np.zeros((8,) * 6, dtype=np.int64)
    for line in (here / "triples.txt").read_text().splitlines():
        i, j, x = map(int, line.split())
        assert 0 <= i <= j < len(labels) and 0 < abs(x) <= 7
        for a in permutations(labels[i]):
            for b in permutations(labels[j]):
                D[a + b] = D[b + a] = sign(a) * sign(b) * x
    assert not np.einsum("ijk,iabjcd->kabcd", c, D, optimize=True).any()
    T = np.einsum("ijk,ijabcd->kabcd", c, D, optimize=True)
    L = np.zeros_like(T)
    for a in permutations((0, 2, 6)):
        for i, j in product((6, 7), repeat=2):
            L[(i, j) + a] = (i - 5) * (j - 5) * sign(a)
    count = 0
    for sig in permutations(range(5)):
        if any(j == k for j, k in enumerate(sig)):
            continue
        expr = (
            ",".join(
                chr(97 + j) + chr(105 + j) + chr(105 + k) for j, k in enumerate(sig)
            )
            + "->abcde"
        )
        r = np.einsum(expr, *[g] * 5, optimize=True)
        assert not ((T + 120 * L) * r).sum()
        count += 1
    assert count == 44
    print(
        "sl3 mixed bracket zero, internal coefficient -120 on", count, "trace products"
    )


e = np.eye(8, dtype=np.int64)
alpha = e[6] + e[7]
beta = e[6] - e[7]
roots = np.vstack(
    [
        2 * (e[i] + s * e[j]) * u
        for i, j in combinations(range(8), 2)
        for s, u in product((-1, 1), repeat=2)
    ]
    + [r for r in product((-1, 1), repeat=8) if prod(r) == 1]
)
r7 = roots[roots @ alpha == 0]


def reps():
    def reflect(r):
        return np.eye(8, dtype=np.int64) * 8 - 2 * np.outer(r, r)

    rr = r7[r7 @ beta == 2][0]
    s = reflect(2 * beta - rr)
    yy = r7[(r7 @ beta == 0) & (r7 @ rr == 4)][0]
    q = reflect(yy - rr) @ s
    return np.stack([4 * e, s // 2, q // 16])


def moments():
    cosets = reps()
    axes = [v for v in product((-1, 1), repeat=7) if prod(v[:6]) == 1]
    rho = np.array([np.diag(v) for v in axes], dtype=np.int64)
    P = np.array([p + (6,) for p in permutations(range(6))])
    comp = np.eye(7, dtype=np.int64)[P]
    A = np.vstack([*e[:6], beta])
    left = A.copy() * 2
    left[6] = beta
    out = Counter()
    for g, z in zip(cosets, [1, 32, 30]):
        h = left @ g @ A.T
        a = (comp[:, None] @ rho[None] @ h).reshape(-1, 7, 7)
        b = a.copy()
        vals = []
        for t in range(1, 8):
            tr = np.trace(b, axis1=-2, axis2=-1)
            assert (tr % 8 == 0).all()
            vals.append(tr // 8)
            c = b @ a
            assert (c % 8 == 0).all()
            b = c // 8
        k, n = np.unique(np.stack(vals, axis=-1), axis=0, return_counts=True)
        for x, y in zip(k, n):
            out[tuple(map(int, x))] += int(y * z)
    return out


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


def dimension():
    data = moments()
    order = sum(data.values())
    assert order == 2903040
    values = [(char(8, x), m) for x, m in data.items()]
    scalar = sum(y[8] * m for (y, tr), m in values)
    covariant = sum(y[7] * tr[1] * m for (y, tr), m in values)
    assert (scalar, covariant) == (186 * order, 630 * order)
    print("W(E7) order", order)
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


u0 = 2 * e[0] + beta
U = lines(roots[roots @ alpha == 2] - alpha)
r = lines(r7[r7 @ u0 == 0])
u = roots[roots @ alpha == 2] - alpha
u = u[u @ u0 == 2] * 3 - u0
B = np.vstack([r, u])
assert len(r) == 36 and len(u) == 27 and (B @ alpha == 0).all() and (B @ u0 == 0).all()
mats = []
for h in U:
    if h @ u0 < 0:
        h = -h
    if np.all(h == u0):
        g = 4 * e
    else:
        assert h @ u0 == 2
        g = 4 * e - np.outer(h - u0, h - u0)
    assert np.array_equal(g @ u0, 4 * h) and np.array_equal(g @ g.T, 16 * e)
    mats.append(g)
P = 6 * e - 3 * np.outer(alpha, alpha) - np.outer(u0, u0)
proj = [P @ g.T // 2 for g in mats]
assert len(mats) == 28 and not any((P @ g.T % 2).any() for g in mats)


def write(f, data):
    print(*np.asarray(data).reshape(-1).tolist(), file=f)


def gg(h):
    if h @ beta < 0:
        h = -h
    if np.all(h == 2 * beta):
        s = 4 * e
    elif h @ beta == 2:
        s = 4 * e - np.outer(h - 2 * beta, h - 2 * beta)
    else:
        x = r7[(r7 @ beta == 2) & (r7 @ h == 4)][0]
        s = (
            (4 * e - np.outer(h - x, h - x))
            @ (4 * e - np.outer(x - 2 * beta, x - 2 * beta))
            // 4
        )
    assert (
        np.array_equal(s @ beta, 2 * h)
        and np.array_equal(s @ alpha, 4 * alpha)
        and np.array_equal(s @ s.T, 16 * e)
    )
    return s


def graph_data(f):
    write(f, [gg(h)[:7, :6].T for h in lines(r7)])
    write(f, lines(r7)[:, :7])
    edges = list(combinations_with_replacement(range(6), 2)) + [
        (j, 6) for j in range(7)
    ]
    perms = [
        [edges.index(tuple(sorted([p[i], p[j]]))) for i, j in edges]
        for t in permutations(range(6))
        for p in [t + (6,)]
    ]
    terms = []
    words = []
    slots = {(i,): i for i in range(28)}

    def encode(w):
        if w not in slots:
            prefix = encode(w[:-1])
            slots[w] = len(slots)
            words.append((prefix, w[-1]))
        return slots[w]

    lines_code = (here / "graphs.txt").read_text().splitlines()
    assert len(lines_code) == 444
    for i, line in enumerate(lines_code):
        code = tuple(map(int, line.split()))
        assert len(code) == 7 and min(code) >= 0 and max(code) < 28
        degrees = Counter(v for edge in code for v in edges[edge])
        parity = {degrees[j] % 2 for j in range(6)}
        assert len(parity) == 1 and degrees[6] % 2 == 0
        if i < 198:
            assert parity == {0} and degrees[6] == 0
        orbit = {tuple(sorted(p[j] for j in code)) for p in perms}
        for obj in sorted(orbit):
            terms.append((i, encode(obj[:4]), encode(obj[4:])))
    assert len(terms) == 46200
    print(len(words), len(terms), file=f)
    write(f, words)
    write(f, terms)


def digit_sum(n):
    return sum(int(i) for i in str(n))


def directions():
    f = StringIO()
    graph_data(f)
    write(f, B)
    write(f, proj)
    write(f, np.array([g @ u0 for g in mats]))
    degree = []
    for i, s in enumerate((here / "moments.txt").read_text().splitlines()):
        t, x, y, z = map(int, s.split())
        if t == -4:
            assert 0 <= x < i and 0 <= y < i and z == 0
            d = degree[x] + degree[y]
        elif t == -1:
            assert y == z == 0 and 1 <= x <= 6
            d = x
        else:
            assert t in [-3, -2, 4] and min(x, y, z) >= 0
            if t < 0:
                assert y == z == 0
            d = digit_sum(x) + digit_sum(y) + digit_sum(z)
            assert d <= 6
            assert "0" not in "".join(str(k) for k in [x, y, z] if k)
        assert 1 <= d <= 7
        degree.append(d)
        print(t, x, y, z, file=f)
    assert Counter(degree) == {1: 1, 2: 2, 3: 4, 4: 9, 5: 19, 6: 45, 7: 42}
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
        assert i not in weights and 0 <= i < 240
        weights[i] = Fraction(q)
    scale = lcm(*(v.denominator for v in weights.values()))
    coeff = [int(scale * weights.get(i, 0)) for i in range(240)]
    tests = []
    for line in result.splitlines():
        values = list(map(int, line.split()))
        assert len(values) == 487
        exact = values[:198] + values[445:]
        assert sum(x * y for x, y in zip(coeff, exact)) == scale * values[198]
        tests.append([v % 1009 for v in values[:198]] + values[199:445])
        assert all(0 <= x < 1009 for x in tests[-1])
    assert len(tests) == 455
    r = rank(tests)
    assert r == dimension()
    print("antisymmetric derivative rank", r, "modulo 1009")
    print(
        "exact rational identities", len(tests), "with", len(weights), "specified terms"
    )


def run():
    triples()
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
