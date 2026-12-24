"""Character bounds in every contributing vector excess."""

import importlib.util
import shutil
import sys
from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

odd = Path(sys.argv[1])
spec = importlib.util.spec_from_file_location("leading_quartic", odd / "quartic.py")
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
N, add, mul, powers, dual, factor, det, grid = (
    q.N,
    q.add,
    q.mul,
    q.powers,
    q.dual,
    q.factor,
    q.det,
    q.grid,
)
for name in ("passive.log", "fifth.log"):
    shutil.copyfile(odd.parent / "wall" / "paths" / "four-spin" / name, name)
shapes, acc, totals = q.compute()
q.report(shapes, acc, totals)
with open("full.log", "w") as f:
    for w in sorted(shapes, key=lambda x: (sum(x), x)):
        if acc[w, 0]:
            print(sum(w), *w, acc[w, 0], *[acc[w, h] for h in range(1, 8)], file=f)


def terms_at(z, hmax=7):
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

    return {
        (h, n): component(1, h, n) for h in range(2, hmax + 1) for n in range(6, 18)
    }, {n: form(17 - n) for n in range(6, 18)}


def compute():
    tot = Counter()
    acc = Counter()
    shapes = [
        w
        for t in combinations_with_replacement(range(-6, 6), 5)
        if 6 <= sum(t) <= 17 and sum(max(-i, 0) for i in t) <= 6
        for w in [t[::-1]]
    ]
    assert len(shapes) > 0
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
            for h in range(2, 8):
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
            for h in range(2, 8):
                totals[h, sum(w)] += acc[w, h] * m
            print(sum(w), *w, m, *[acc[w, h] for h in range(2, 8)])

    for h in range(2, 7):
        for n in range(6, 18):
            assert totals[h, n] == tot[h, n], (h, n, totals[h, n], tot[h, n])


with open("terms.log", "w") as f, redirect_stdout(f):
    compute()
a = Counter()
for z, count in grid():
    H = powers(N, 14, z)
    E = powers(N, 5, z, True)

    @cache
    def alt(m, h, H=H):
        if h == 0:
            return H[0]
        result = [0] * N
        for k in range(1, h + 1):
            J = add(mul(H[m], dual(H[1])), H[m - 1], -1)
            L = [0] * N
            for i, x in enumerate(J):
                L[i * k % N] += x
            result = add(result, mul(alt(m, h - k), L), (-1) ** (k - 1))
        assert not any(i % h for i in result)
        return [x // h for x in result]

    for profile in [(5, 0, 0, 1), (4, 1, 1), (3, 3), (6, 0, 1), (5, 2)]:
        x = mul(dual(det(z, (5, 1, 1, 1, 1))), det(z, [0] * 5))
        for i, j in enumerate(profile, 2):
            x = mul(x, alt(i, j))
        a[profile] += count * x[0]
for (p, v), c in zip(a.items(), (79, 580, 483, 414, 1591)):
    assert divmod(v, (N - 1) * N**3) == (c, 0)
    print("excess-nine profile", *p, c)
