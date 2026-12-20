"""The tensor-branch linear shift and its complete central four-current square."""

from itertools import combinations_with_replacement, product
from pathlib import Path

import flint
import sympy as sy

from heat import LETTERS, MOMENTA, SPIN, E, bracket, cross, dot, lin
from restriction import act, det, skew


def sc(y, r):
    return tuple(k * r for k in y)


def plus(y, t):
    return lin(y, 1, t, 1)


def minus(y, t):
    return lin(y, 1, t, -1)


def tag(w):
    return w[0] == "O"


def flip(w, v):
    return "XAO".index(w[0]) > "XAO".index(v[0])


def allbr(w, v):
    if flip(w, v):
        for k, p, l, u in bracket(v, w):
            yield k, p, sc(l, -1), u
    else:
        yield from bracket(w, v)


def shift(w, v):
    z = tag(w) ^ tag(v)
    if flip(w, v):
        return {i: sc(x, -1) for i, x in shift(v, w).items()}
    t, p, l, u = w
    a, q, m, r = v
    h = plus(p, q)
    if not z:
        b = cross(p, q)
        if t == "A" and a == "A":
            return {0: sc(b, 2 * l[0] * m[0] + l[1] * m[2] + l[2] * m[1])}
        if t == "X" and a == "X":
            return {
                1: sc(b, dot(p, l) * dot(q, m)),
                2: sc(b, dot(p, m) * dot(q, l)),
                3: sc(b, dot(p, l) * dot(p, m) + dot(q, l) * dot(q, m)),
            }
        if t == "O":
            k = skew(u, r)
            return {
                7: sc(b, k * det(minus(p, q), l, m)),
                8: sc(cross(h, lin(l, det(p, q, m), m, det(p, q, l))), k),
            }
        return {}
    b = det(p, q, m)
    if t == "X":
        return {4: sc(r, b * dot(p, l)), 5: sc(r, b * dot(q, l))}
    if t == "A":
        return {6: sc(act(l, r), b)}
    assert False


def twice(w, q, x):
    k, p, l, u = w
    if k == "X":
        if len(x) == 2:
            return sc(x, 2 * dot(q, l) + dot(p, l))
        return lin(x, 2 * dot(plus(q, p), l), l, -2 * dot(x, p))
    if k == "A":
        return sc(act(l, x), 2) if len(x) == 2 else (0, 0, 0)
    # action on parity-shifted module
    if len(x) == 2:
        return sc(cross(plus(p, q), l), -2 * skew(x, u))
    return sc(u, -2 * dot(l, x))


def ce(t):
    out = [[0] * 9 for _ in range(2 if sum(map(tag, t)) % 2 else 3)]

    def put(i, y, s):
        assert len(y) == len(out)
        for r, a in zip(out, y):
            r[i] += s * a

    for i in range(3):
        a, b, c = t[i:] + t[:i]
        s = (-1) ** (tag(a) * tag(c))
        for j, x in shift(b, c).items():
            put(j, twice(a, plus(b[1], c[1]), x), s)
        for w in allbr(a, b):
            for j, y in shift(w, c).items():
                put(j, y, -s)
    return out


def f(w, v):
    """Twice the potential or the spinor in M5_GS.md, so the square is multiplied by four."""
    if flip(w, v):
        return sc(f(v, w), -1)
    t, p, l, u = w
    a, q, m, r = v
    if t == "X" and a == "A":
        return (0, 0, 0)
    if t == "X" and a == "X":
        return sc(minus(p, q), dot(p, l) * dot(q, m))
    if t == "A" and a == "A":
        return sc(minus(q, p), 2 * (2 * l[0] * m[0] + l[1] * m[2] + l[2] * m[1]))
    if t == "O":
        k = skew(u, r)
        return sc(
            plus(
                sc(minus(q, p), det(minus(p, q), l, m)),
                lin(l, 2 * det(p, q, m), m, 2 * det(p, q, l)),
            ),
            k,
        )
    if t == "X":
        return sc(r, 2 * dot(p, l) * det(p, q, m))
    if t == "A":
        return sc(act(l, r), 4 * det(p, q, m))


def tree(t):
    tot = [0, 0]
    for i in range(1, 4):
        j, k = [x for x in range(1, 4) if x != i]
        s = (-1) ** sum(not (tag(t[l]) and tag(t[i])) for l in range(1, i))
        v = f(t[0], t[i])
        w = f(t[j], t[k])
        h = plus(t[j][1], t[k][1])
        if len(v) == 2:
            tot[1] += s * skew(v, w)
        else:
            tot[0] += s * dot(v, cross(h, w))
    return tot


def classification():
    cols = []
    for kinds in combinations_with_replacement(range(3), 2):
        for z in product(*(LETTERS[i] for i in kinds)):
            w, v = tuple((i, p, r, u) for (i, r, u), p in zip(z, E[:2]))
            A = shift(w, v)
            d = 2 if tag(w) ^ tag(v) else 3
            if A:
                cols.extend(
                    [[A.get(i, [0] * d)[k] for i in range(9)] for k in range(d)]
                )
            ans = f(w, v)
            if d == 3:
                ans = cross(plus(w[1], v[1]), ans)
            ans2 = (
                tuple(2 * dot(row, (2, -1, 0, 0, 1, 0, 2, 1, 1)) for row in cols[-d:])
                if A
                else (0,) * d
            )
            assert ans == ans2
    assert flint.fmpz_mat(cols).rank() == 9
    print("independent columns", 9)
    rows = []
    n = 0
    for kinds in combinations_with_replacement(range(3), 3):
        for z in product(*(LETTERS[i] for i in kinds)):
            rows.extend(ce(tuple((i, p, v, u) for (i, v, u), p in zip(z, E))))
            n += 1
    r = flint.fmpq_mat(rows)
    k = flint.fmpq_mat([[i] for i in (2, -1, 0, 0, 1, 0, 2, 1, 1)])
    assert n == 702 and r.rank() == 8 and not any((r * k).entries())
    print(
        "triples", n, "components", len(rows), "rank", r.rank(), "kernel", k.entries()
    )


def central():
    lines = Path("ward/frame.in").read_text().splitlines()
    N = sy.symbols("Q_5")
    counts = [0] * 4
    for line in lines:
        x, a, o, *v = map(int, line.split())
        pp, qq, b, c = v[4:]
        w = [
            (k, p, r, u)
            for i, p, t in zip([0] * x + [1] * a + [2] * o, MOMENTA, v[:4])
            for k, r, u in (LETTERS[i][t],)
        ]
        beta, psi = tree(w)
        assert 2 * (beta + psi) == -pp
        counts[int(bool(beta)) + 2 * int(bool(psi))] += 1
        # The actual tree is (beta+psi)/4. Clear the common denominator 1152.
        P = 3 * pp + 12 * b - 24 * c
        Q = 3 * qq + 3 * b - 6 * c
        stack = N * (P - 4 * Q) - 6 * (N**3 - N) * (beta + psi)
        assert sy.expand(stack - 3 * (N**3 * pp - 4 * N * qq)) == 0
        # Contraction representatives differ by the two exact columns.
        assert (
            sy.expand(N**3 * P - 4 * N * Q - stack - (N**3 - N) * (12 * b - 24 * c))
            == 0
        )
    assert len(lines) == 1021
    print("four-wave rows", len(lines), "neither, beta only, psi only, both", counts)
    _, v = SPIN
    planar = (
        ("A", E[0], E[0], ()),
        ("A", E[1], E[1], ()),
        ("O", (-1, 0, 0), E[2], v),
        ("O", (0, -1, 0), E[2], v),
    )
    cartan = tuple(("A", p, E[0], ()) for p in MOMENTA)
    assert tree(planar) == [0, 16] and tree(cartan) == [-192, 0]
    print(
        "classical square H^4",
        sum(tree(cartan)) // 4,
        "coplanar",
        sum(tree(planar)) // 4,
    )


def charges():
    N, i = sy.symbols("Q_5 i", positive=True, integer=True)
    charge = (N + 1 - 2 * i) / 2
    assert sy.expand(sy.summation(charge, (i, 1, N))) == 0
    length = sy.factor(sy.summation(charge**2, (i, 1, N)))
    assert sy.expand(12 * length + N - N**3) == 0
    print("A squared Weyl length", length)
    d = sy.factor(sy.summation((N - i) ** 2, (i, 1, N)))
    assert sy.expand(12 * d - (2 * N - 2) * N * (2 * N - 1)) == 0
    print("D squared Weyl length", d)
    for n, dual, dimension in [(6, 12, 78), (7, 18, 133), (8, 30, 248)]:
        C = 2 * sy.eye(n)
        for j, k in [(j, j + 1) for j in range(n - 2)] + [(2, n - 1)]:
            C[j, k] = C[k, j] = -1
        length = sum(C.inv())
        assert 12 * length == dual * dimension
        print(
            "E", n, "squared Weyl length", length, "c_L equal weights", n + 48 * length
        )


if __name__ == "__main__":
    classification()
    central()
    charges()
