"""The strict vector bracket on the first symbols with four closed two-forms."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "curvature-coupling/third-order/uniqueness/weight25"))
from rows import add, dual, factor, mul, powers

N = 19
rho = [4, 3, 2, 1, 0]


def sign(t):
    return (-1) ** sum(a > b for i, b in enumerate(t) for a in t[:i])


terms = [(i, sign(i)) for i in permutations(range(5))]


def det(z, lam):
    a = [0] * N
    values = [x + r for x, r in zip(lam, rho)]
    for (i, j, k, t, m), sg in terms:
        a[
            (
                z[i] * values[0]
                + z[j] * values[1]
                + z[k] * values[2]
                + z[t] * values[3]
                + z[m] * values[4]
            )
            % N
        ] += sg
    return a


def grid():
    seen = set()
    for z in combinations(range(N), 5):
        if sum(z) % N or z in seen:
            continue
        orbit = {tuple(sorted(i * j % N for i in z)) for j in range(1, N)}
        seen.update(orbit)
        yield z, len(orbit)
    assert len(seen) * N == comb(N, 5)


def terms_at(z):
    H = powers(N, 19, z)
    E = powers(N, 5, z, True)

    @cache
    def adams(v, j, k):
        jet = (
            add(mul(H[j + 1], dual(H[1])), H[j], -1)
            if v
            else add(mul(H[j + 1], H[1]), H[j + 2], -1)
        )
        out = [0] * N
        for i, t in enumerate(jet):
            out[i * k % N] += t
        return out

    @cache
    def component(v, h, n):
        if h == n == 0:
            return H[0]
        if h == 0 or n < 0:
            return [0] * N
        result = [0] * N
        for k in range(1, h + 1):
            for j in range(v, n // k + 1):
                if n - j * k < (h - k) * v:
                    continue
                result = add(
                    result,
                    mul(adams(v, j, k), component(v, h - k, n - j * k)),
                    (-1) ** (v * (k - 1)),
                )
        assert all(x >= 0 and not x % h for x in result)
        return [x // h for x in result]

    def form(n):
        result = [0] * N
        for i in range(min(5, n) + 1):
            result = add(result, mul(E[i], component(0, 4, n - i)), (-1) ** i)
        assert all(x >= 0 for x in result)
        return result

    return {(h, n): component(1, h, n) for h in range(1, 8) for n in range(3, 8)}, {
        n: form(17 - n) for n in range(3, 8)
    }


def compute():
    tot = Counter()
    acc = Counter()
    shapes = [
        w
        for t in combinations_with_replacement(range(-7, 6), 5)
        if 3 <= sum(t) <= 7 and sum(max(-i, 0) for i in t) <= 7
        for w in [t[::-1]]
    ]
    assert len(shapes) == 683
    for z, count in grid():
        V, F = terms_at(z)
        den = factor(N, z)
        d = det(z, [0] * 5)
        assert den == mul(d, dual(d))
        v = {k: mul(v, d) for k, v in V.items()}
        f = {k: mul(a, dual(d)) for k, a in F.items()}
        for (h, n), y in V.items():
            tot[h, n] += count * mul(y, mul(den, F[n]))[0]
        for w in shapes:
            a = det(z, w)
            n = sum(w)
            acc[w, 0] += count * mul(a, f[n])[0]
            for h in range(1, 8):
                acc[w, h] += count * sum(x * y for x, y in zip(a, v[h, n]))
    for C in [tot, acc]:
        for k, t in C.items():
            q, r = divmod(t, (N - 1) * N**3)
            assert not r and q >= 0, (k, t)
            C[k] = q
    totals = Counter()
    for w in sorted(shapes, key=lambda x: (sum(x), x)):
        m = acc[w, 0]
        if m:
            for h in range(1, 8):
                totals[h, sum(w)] += acc[w, h] * m

    for h in range(1, 8):
        for n in range(3, 8):
            assert totals[h, n] == tot[h, n], (h, n, totals[h, n], tot[h, n])
    return shapes, acc, totals


def passive(name):
    data = root / "quantization/wall/paths/four-spin" / name
    result = {}
    for line in data.read_text().splitlines():
        row = line.split()
        if len(row) == 7 and row[0].isdigit():
            weight = tuple(9 - int(x) for x in row[1:6][::-1])
            assert sum(weight) == int(row[0])
            assert weight not in result
            result[weight] = int(row[-1])
    return Counter(result)


def report(shapes, acc, totals):
    low = passive("passive.log")
    high = passive("fifth.log")
    plus = Counter()
    minus = Counter()
    signatures = Counter()
    correction = Counter()
    print("excess, bracket columns from one through seven vectors")
    for e in range(3, 8):
        print(e, *[totals[h, e] for h in range(1, 8)])
    print(
        "excess, vector highest weight, four-form multiplicity, signed top multiplicity"
    )
    for w in sorted(shapes, key=lambda t: (sum(t), t)):
        m = acc[w, 0]
        if not m:
            continue
        e = sum(w)
        # At excess seven this gives H^7 minus H^6 separately in each type.
        d = sum((-1) ** (e - h) * acc[w, h] for h in range(1, e + 1))
        correction[e] += high[w] * m
        d += (-1) ** (e - 6) * high[w] if e >= 6 else 0
        if e <= 5:
            assert d == low[w]
        if e == 6:
            assert d >= 0
        if d:
            print(e, *w, m, d)
            signatures[e] += 1
            plus[e] += m * max(d, 0)
            minus[e] += m * max(-d, 0)
    print("excess, types, fifth correction, positive, negative")
    for e in range(3, 8):
        print(e, signatures[e], correction[e], plus[e], minus[e])
    assert [plus[e] for e in range(3, 8)] == [1, 130, 1666, 7862, 13291]
    assert sum(minus.values()) == minus[7] == 118
    assert sum(correction.values()) == correction[6] == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    report(*compute())
