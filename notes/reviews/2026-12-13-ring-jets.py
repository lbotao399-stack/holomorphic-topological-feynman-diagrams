"""Independent Wilson ring reduction at arbitrary angular Taylor order."""

from functools import cache
from itertools import product
from collections import defaultdict
from math import comb, factorial, prod
import json
from pathlib import Path
from flint import fmpq as Q, fmpq_mat, fmpq_poly as U, fmpz_mpoly_ctx

t = U([0, 1])
half = Q(1, 2)
coords = ["1", "zeta2", "zeta3", "zeta4", "log2", "zeta2 log2"]


@cache
def geometries(alt):
    # a,b radial shares. P=y/(1-x), Q=x/(1-y) on the folded triangle.
    ring = fmpz_mpoly_ctx.get(tuple("abPQXYulr"))
    a, b, p, q, x, y, h, l, r = ring.gens()
    rows = []
    for sx, sy in (product((0, 1), repeat=2) if alt else [(0, 0)]):
        sign = 1 if sx != sy else -1
        if alt:
            # Stationarity in unit A and B arc shifts.
            u = (1 - y if sy else y) - sign * h * (y if sx else x * p)
            v = (x if sx else 1 - x) - sign * h * (x if sy == 0 else y * q)
            m = sign * h
        else:
            u = h + p * (1 - h)
            v = 1 - h + q * h
            m = -1
        left = l + a * (u - l)
        right = r + b * (v - r)
        det = 1 - a * b * p * q * m * m
        L = left + a * p * m * right
        M = right + b * q * m * left
        rows.append((sign, (1 - a) * (1 - b), (L, det - L, M, det - M)))
    return rows


@cache
def expansion(alt, odd, word):
    out = defaultdict(lambda: Q(0))
    for sign, jac, shares in geometries(alt):
        f = sign**odd * jac * prod(x**e for x, e in zip(shares, word))
        for (a, b, i, j, u, v, d, l, r), c in f.terms():
            out[a, b, i, j, u, v, d if alt else -1] += Q(
                c, (l + 1) * (r + 1) * (1 if alt else d + 1)
            )
    return {k: c for k, c in out.items() if c}


@cache
def primitive(i, j, u, v, alt):
    # Integrate P at fixed z=PQ first.
    d = 1 + u + v + alt
    a = defaultdict(lambda: Q(0))
    b = defaultdict(lambda: Q(0))
    for l, r in product(range(u + 2), range(v + 2)):
        c = (-1) ** (l + r) * comb(u + 1, l) * comb(v + 1, r)
        e = i + v + alt + l
        f = j + u + alt + r
        if e == f:
            b[e] += c
        else:
            a[f] += Q(c, e - f)
            a[e] -= Q(c, e - f)
    out = defaultdict(U)
    simple = U([])
    zeta = U([])
    for e in set(a) | set(b):
        f = prod((k - e - t for k in range(1, d + 1)), start=U([1])) / factorial(d)
        D = f * b[e]
        C = f * a[e] - D.derivative()
        simple += C
        zeta += D
        for k in range(min(0, e - d), max(0, e - d)):
            n = C * (t + k) + D
            if k < 0:
                q, r = divmod(n, (t + k) ** 2)
                assert not r
                out[()] += q
            else:
                out[k, k] -= n
    assert not simple
    return dict(out), zeta


@cache
def denominator(roots):
    return prod((t + k * half for k in roots), start=U([1]))


def rational(rows, num, roots):
    if not num:
        return
    q, num = divmod(num, denominator(roots))
    rows[()] += q
    for k in set(roots):
        order = roots.count(k)
        rest = tuple(j - k for j in roots if j != k)
        x = num(t - k * half)
        y = denominator(rest)
        # Local Taylor series at this pole.
        for d in range(order):
            z = x[d] / y[0]
            rows[k, order - d] += z
            x -= z * y * t**d


@cache
def initial(alt, word, m):
    a, b = defaultdict(lambda: Q(0)), defaultdict(lambda: Q(0))
    J = sum(word)
    binom = 1
    data = expansion(alt, m % 2, word)
    for (A, B, i, j, u, v, d), value in data.items():
        assert i <= A and j <= B and d <= A + B
        if d == A + B:
            assert i + v >= A and j + u >= B
        roots = (2 * A, 2 * B) + ((d,) if alt else ())
        weight = value * binom / (2 if alt else 1)
        R, S = primitive(i, j, u, v, alt)
        for key, num in R.items():
            rational(a, weight * num, roots + tuple(2 * k for k in key))
        rational(b, weight * S, roots)
    assert not a[()] and not b[()]
    R = {k: x for k, x in a.items() if x}
    S = {k: x for k, x in b.items() if x}
    assert all(d <= (1 if k % 2 else 2 + alt) for k, d in R)
    assert all(d <= (1 if k % 2 else 2) for k, d in S)
    assert all(not sum(x for (k, d), x in row.items() if d == 1) for row in (R, S))
    assert not sum(x * (-k * half if d == 1 else 1) for (k, d), x in S.items())
    for k in {k for k, n in set(R) | set(S) if k % 2}:
        shift = finite(half, 2, (k + 1) // 2)
        assert not R.get((k, 1), 0) + shift * S.get((k, 1), 0)
        if not m:
            assert not S.get((k, 1), 0)
    return R, S


def collect(alt, word, m):
    J = sum(word)
    B = prod(
        (t - (m + 1) * half + j for j in range(1, J + 1)), start=U([1])
    ) / factorial(J)

    def multiply(row):
        out = defaultdict(lambda: Q(0))
        for (k, d), x in row.items():
            rational(out, x * B, (k,) * d)
        assert not out[()]
        return {k: x for k, x in out.items() if x}

    return tuple(multiply(r) for r in initial(alt, word, m % 2))


@cache
def finite(r, n, end):
    return sum((1 / (r + j) ** n for j in range(end)), start=Q(0))


def moment(alt, word, m):
    R, S = collect(alt, word, m)
    out = [Q(0)] * 6
    r = Q(1) if m % 2 else half
    start = m // 2
    # Z(t) is the trigamma tail on the original lattice.
    A = defaultdict(lambda: Q(0), R)
    for (k, d), x in S.items():
        steps = (k + 1) // 2
        for l in range(steps):
            rational(A, U([x]), (k,) * d + (2 * l, 2 * l))
        if k % 2:
            assert d == 1
            out[2] += x * (Q(7, 2) if r == 1 else 7)
            if r == half:
                out[5] -= 6 * x
        elif d == 1:
            out[2] += x * (2 if r == 1 else Q(7, 2))
            if r == half:
                out[5] += 6 * x
        else:
            out[3] += x * (Q(7, 4) if r == 1 else Q(75, 4))
        r0 = half if (r + k * half).q == 2 else Q(1)
        count = int(r + k * half - r0) + start
        for j in range(count):
            y = r0 + j
            c = x / y**d
            shift = int(y + k % 2 * half - r)
            out[1] -= c * (1 if r == 1 else 3)
            out[0] += c * finite(r, 2, shift)
    assert not A[()]
    del A[()]
    assert not sum(x for (k, d), x in A.items() if d == 1)
    for (k, d), x in A.items():
        r0 = half if (r + k * half).q == 2 else Q(1)
        count = int(r + k * half - r0) + start
        if d == 1:
            if r0 == half:
                out[4] += 2 * x
        else:
            out[d - 1] += x * (2**d - 1 if r0 == half else 1)
        out[0] -= x * finite(r0, d, count)
    assert not any(out[4:]) and (alt or not out[2])
    return tuple(out[:4])


def check():
    d = (
        Path(__file__).resolve().parents[2]
        / "explore/line-defects/4d-cs-crossing/chambers"
    )
    reference = json.loads((d / "ring_jets.json").read_bytes())
    out = {}
    word = (2, 0, 2, 0)
    for alt, key in enumerate(("adjacent", "alternating")):
        result = out[key] = {}
        for z, x in reference[key]["moments"].items():
            assert list(map(str, moment(alt, tuple(map(int, z)), 0))) == x
        result["matched"] = len(reference[key]["moments"])
        for parity in range(2):
            F = initial(alt, word, parity)
            assert F[1]
            rows = [moment(alt, word, parity + 2 * h) for h in range(12)]
            for j in range(7):
                n = j + (parity + 1) * half
                R, S = [
                    sum(x / (n + k * half) ** d for (k, d), x in row.items())
                    for row in F
                ]
                A = finite((parity + 1) * half, 2, j)
                want = R - S * A, S * (1 if parity else 3), Q(0), Q(0)
                assert want == tuple(
                    sum((-1) ** l * comb(5, l) * rows[j + l][k] for l in range(6))
                    for k in range(4)
                )
            D = fmpq_mat(
                [[r[j] for j in range(2 if alt else 3, 4)] for r in rows[: 1 + alt]]
            ).det()
            assert D
            result[str(parity)] = dict(
                first=[list(map(str, r)) for r in rows[:2]],
                det=str(D),
                S=[[int(k), int(d), str(x)] for (k, d), x in sorted(F[1].items())],
            )
    return out


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
