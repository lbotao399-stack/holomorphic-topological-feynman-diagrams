"""E7 primitive trace ratios from the two cosets of the A1 complement."""

from collections import defaultdict
from fractions import Fraction as F
from math import comb, isqrt

DEGREES = (2, 6, 8, 10, 12, 14, 18)


def shell(n, charge):
    # For w in 2E8, w^2=8n and w_7-w_8=2*charge. Use the
    # E7 Cartan (x1,...,x6,x7,x7). Keep all charges doubled.
    def rec(m, prefix, left):
        if len(prefix) == 6:
            # w_7+w_8 = h,  w_7-w_8 = 2*charge.
            h2 = 2 * left - 4 * charge**2
            if h2 < 0 or isqrt(h2) ** 2 != h2:
                return
            for h in sorted({isqrt(h2), -isqrt(h2)}):
                if (sum(prefix) + h) % 4 == 0 and (h + 2 * charge) % 4 == 2 * m:
                    yield (*prefix, h)
            return
        for k in range(-isqrt(left), isqrt(left) + 1):
            if k % 2 == m:
                yield from rec(m, (*prefix, k), left - k * k)

    for m in (0, 1):
        yield from rec(m, (), 8 * n)


def gradients(weights, point):
    rows = [[0] * 7 for d in DEGREES]
    for w in weights:
        y = sum(a * b for a, b in zip(w, point))
        for row, d in zip(rows, DEGREES):
            c = d * y ** (d - 1)
            for j, v in enumerate(w):
                row[j] += v * c
    return rows


def det(rows):
    a = [list(r) for r in rows]
    sign = prev = 1
    for i in range(6):
        j = next((j for j in range(i, 7) if a[j][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        for j in range(i + 1, 7):
            for k in range(i + 1, 7):
                a[j][k], rem = divmod(a[i][i] * a[j][k] - a[j][i] * a[i][k], prev)
                assert rem == 0
        prev = a[i][i]
    return sign * a[-1][-1]


def index(point):
    g = gradients(shell(1, 1), point)
    z = det(g)
    assert z
    print(
        "Cartan", point, "56 Jacobian mod 1009", z * pow(2, -sum(DEGREES), 1009) % 1009
    )

    def row(n, charge):
        h = gradients(shell(n, charge), point)
        return [F(det(g[:j] + [r] + g[j + 1 :]), z) for j, r in enumerate(h)]

    return row(1, 0), row(2, 1)


def initial():
    for n in (1, 2):
        for c in (0, 1):
            print("n charge size", n, c, len(list(shell(n, c))))
    r, s = index((1, 2, 4, 8, 16, 32, 64))
    assert (r, s) == index((2, -3, 7, 11, 19, 31, 53))
    print("degree root shell E8 transfer_q1")
    for d, rj, sj in zip(DEGREES, r, s):
        print(d, rj, sj, rj + 2, sj + 144 - 56 * rj)


# Independent Fourier test. Group raw D8+ charges by their squared norm,
# parity and doubled external charge. Track their vector sum as well,
# so one pass recovers all Cartan gradients for both Θ and its SU(2) Hessian.

LAST = 11
ONE = (1,) + (0,) * LAST


def raw(point):
    bound = 8 * LAST
    plain = defaultdict(lambda: [0] * 8)
    weighted = defaultdict(lambda: [0] * 8)
    for half in range(2):
        choices = [j for j in range(-isqrt(bound), isqrt(bound) + 1) if j % 2 == half]
        state = {(0, 0, 0): [1]}
        for j0, x in enumerate(point[:6]):
            next_state = defaultdict(lambda size=j0 + 2: [0] * size)
            for (n, p, t), v in state.items():
                for j in choices:
                    if n + j * j > bound:
                        continue
                    out = next_state[n + j * j, (p + j) % 4, t + x * j]
                    for i, a in enumerate(v):
                        out[i] += a
                    out[-1] += j * v[0]
            state = dict(next_state)
        pairs = defaultdict(list)
        for a in choices:
            for b in choices:
                pairs[-(a + b) % 4].append((a * a + b * b, a + b, (a - b) ** 2))
        for (n, p, t), v in state.items():
            for u, h, w in pairs[p]:
                if n + u > bound:
                    continue
                assert (n + u) % 8 == 0
                key = (n + u) // 8, t + h * point[6]
                for i, z in enumerate((*v, v[0] * h)):
                    plain[key][i] += z
                    weighted[key][i] += w * z
    return plain, weighted


def fourier(table, point, den):
    base = gradients(shell(1, 1), point)
    d = det(base)
    assert d
    values = [0] * (LAST + 1)
    rows = [[[0] * 7 for _ in DEGREES] for _ in values]
    for (n, z), v in table.items():
        values[n] += v[0]
        for row, k in zip(rows[n], DEGREES):
            y = k * z ** (k - 1)
            for j, t in enumerate(v[1:]):
                row[j] += t * y
    return [tuple(F(t, den) for t in values)] + [
        tuple(F(det(base[:i] + [mat[i]] + base[i + 1 :]), d * den) for mat in rows)
        for i in range(len(DEGREES))
    ]


def mul(*series):
    out = ONE
    for b in series:
        out = tuple(
            sum(out[n - i] * b[i] for i in range(n + 1)) for n in range(LAST + 1)
        )
    return out


def sub(a, b, c=1):
    return tuple(x - c * y for x, y in zip(a, b))


def scale(a, b):
    return tuple(a * x for x in b)


def eisenstein(d, c):
    return (1,) + tuple(
        c * sum(k ** (d - 1) for k in range(1, n + 1) if n % k == 0)
        for n in range(1, LAST + 1)
    )


def test():
    point = (1, 2, 3, 4, 5, 6, 7)
    a, b = raw(point)
    e, *t = fourier(a, point, 1)
    u, *v = fourier(b, point, 16)
    E2, E4, E6 = eisenstein(2, -24), eisenstein(4, 240), eisenstein(6, -504)
    delta = (0, 1) + (0,) * (LAST - 1)
    for n in range(1, LAST):
        delta = mul(
            delta,
            tuple(
                (-1) ** (k // n) * comb(24, k // n) if not k % n else 0
                for k in range(LAST + 1)
            ),
        )
    assert e == E4 and u == scale(F(1, 24), sub(mul(E2, E4), E6))
    assert t[0] == scale(F(1, 6), u)
    transfers = [
        ONE,
        E4,
        E6,
        mul(E4, E4),
        mul(E4, E6),
        sub(mul(E4, E4, E4), delta, F(86400, 29)),
        sub(mul(E4, E4, E4, E4), mul(E4, delta), F(-101260800, 1229)),
    ]
    restrictions = [
        None,
        scale(0, ONE),
        scale(12, ONE),
        scale(0, ONE),
        scale(-28, E4),
        scale(F(600, 29), E6),
        scale(F(-109200, 1229), mul(E4, E6)),
    ]
    for d, T, B, A, L in zip(DEGREES, t, v, transfers, restrictions):
        assert scale(2, sub(mul(B, e), mul(T, u))) == mul(delta, A)
        if L is not None:
            assert T == mul(delta, L)
        for N, k in [(0, 12), (0, 24), (1, 11), (16, 4), (24, 0)]:
            left = scale(
                2,
                sub(sub(scale(k, mul(B, e)), mul(E2, T, e)), mul(T, u), -(24 - N - k)),
            )
            LN = sub(E6, scale(N, u), -1)
            right = sub(scale(k, mul(delta, A)), mul(T, LN), 2)
            assert left == right
        print("degree", d, "transfer q^0..3", *(str(x) for x in A[:4]))
    print(
        f"direct E8 weights through q^{LAST}, transfer through q^{LAST - 1}, all seven primitive degrees pass"
    )


if __name__ == "__main__":
    initial()
    test()
