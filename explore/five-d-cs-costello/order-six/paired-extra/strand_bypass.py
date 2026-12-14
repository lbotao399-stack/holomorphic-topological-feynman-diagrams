"""Simultaneous bypass tests, with exact signed gamma mixtures."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod
from collections import Counter
from pathlib import Path
from hashlib import sha256
import sys, json, subprocess
from tempfile import TemporaryFile
import strand_paths as path


@lru_cache(None)
def mixture(code):
    # Laplace transform as a sum of powers of simple poles.
    total = 9 if isinstance(code, tuple) else 7
    if not isinstance(code, tuple):
        code = tuple((code >> (3 * i)) & 7 for i in range(7))
    a = code[0]
    weights = {i * i: c for i, c in enumerate(code) if i and c}
    assert a >= 1 and weights and sum(code) <= total
    ans = []
    for rate, m in weights.items():
        table = [Q(1)] + [Q(0)] * (m - 1)
        for r, q in weights.items():
            if rate == r:
                continue
            u = [
                Q(rate, rate - r) ** q * comb(q + j - 1, j) * Q(r, r - rate) ** j
                for j in range(m)
            ]
            table = [sum(table[j] * u[i - j] for j in range(i + 1)) for i in range(m)]
        ans.extend((a, rate, m - i, c) for i, c in enumerate(table) if c)
    for x in range(total + 1):
        assert sum(c * Q(1, 1 + rate * x) ** r for a, rate, r, c in ans) == prod(
            Q(1, 1 + rate * x) ** m for rate, m in weights.items()
        )
    return ans


@lru_cache(None)
def beta(a, b):
    return Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


@lru_cache(None)
def integral(p, q, n, L):
    if L == 1:
        return beta(p + 1, q + 1), Q(0)
    c = Counter()
    for i in range(p + 1):
        for j in range(q + 1):
            c[i + j + 1 - n] += (
                (-1) ** (p - i + j) * comb(p, i) * comb(q, j) * L ** (q - j)
            )
    d = (L - 1) ** (p + q + 1)
    return sum(v * (Q(L) ** k - 1) / k for k, v in c.items() if k) / d, Q(c[0], d)


@lru_cache(None)
def compare(a, r, b, s, L):
    # Prob(BP(a,r) < L BP(s,b)).
    n = a + r - 1
    p = q = Q(0)
    for j in range(a, n + 1):
        x, y = integral(s + j - 1, b + n - j - 1, n, L)
        w = comb(n, j) * L**j / beta(s, b)
        p += w * x
        q += w * y
    return p, q


@lru_cache(None)
def logarithm(m):
    if m == 1:
        return Q(), Q()
    if m > 2 and m % 2 == 0:
        x, y = logarithm(m // 2)
        a, b = logarithm(2)
        return a + x, b + y
    if m > 2:
        x, y = logarithm(m // (3 if m % 3 == 0 else 5))
        d = 3 if m % 3 == 0 else 5
        assert m % d == 0
        a, b = logarithm(d - 1)
        l, h = logfrac(Q(1, 2 * d - 1))
        return x + a + l, y + b + h
    return logfrac(Q(1, 3))


def logfrac(z):
    n = 48
    s = sum(2 * z ** (2 * k + 1) / (2 * k + 1) for k in range(n))
    return s, s + 2 * z ** (2 * n + 1) / (2 * n + 1) / (1 - z * z)


def probability(u, v):
    c = Counter()
    for a, i, r, x in mixture(u):
        for b, j, s, y in mixture(v):
            p, q = compare(a, r, b, s, i * j)
            c[0] += x * y * p
            c[i * j] += x * y * q
    lower = upper = c.pop(0)
    for m, t in c.items():
        if t:
            r, s = logarithm(m)
            lower += min(r * t, s * t)
            upper += max(r * t, s * t)
    assert 0 < lower <= upper < 1
    assert (upper - lower) < Q(1, 10**15)
    return lower * 10**6 // 1


here = Path(__file__).resolve().parent


def table():
    keys = (here / "strand_bypass.pairs").read_text().splitlines()
    rows = []
    for key in keys:
        x, y = map(int, key.split())
        rows.append(f"{x} {y} {probability(x,y)}\n")
    return str(len(rows)) + "\n" + "".join(rows) + path.table()


def generate(binary, p, tab):
    with TemporaryFile("w+t") as output:
        with subprocess.Popen(
            [binary], stdin=subprocess.PIPE, stdout=output, text=True
        ) as proc:
            proc.stdin.write(tab)
            for i, (g, w, _) in enumerate(p):
                proc.stdin.write(
                    "\n".join(path.sweep.gen(i, path.sweep.b.sc.GRAPHS[g], w)) + "\n"
                )
        assert proc.returncode == 0
        output.seek(0)
        return output.read()


def receipt(data, p, F, tab):
    old = "".join(row.split(" ", 3)[3] + "\n" for row in data.splitlines())
    base = path.receipt(old, p, F)
    assert base == json.loads((here / "strand_paths.json").read_text())
    rows = [list(map(int, x.split())) for x in data.splitlines()]
    widths = Counter()
    for idx, (
        (gain, packed, active, prior, _, _, j, lo, full, part, rej, rec),
        (_, _, w),
    ) in enumerate(zip(rows, p, strict=True)):
        assert (
            j == idx and gain >= 0 and packed >= 0 and gain + packed <= active * 10**6
        )
        r = (lo + part) * 10**6 - rej - prior - gain - packed
        assert r >= 0
        v, m = path.sweep.b.prim(w)
        widths[v] += m * Q(r, 10**6 * 720**2)
    limits = {}
    top = json.loads((here.parent / "cartan" / "mesh_bounds.json").read_text())[
        "sixth20"
    ]
    roots = json.loads((here / "strand_four.json").read_text())
    for h in (4, 5):
        d = str(2 * h - 6)
        s = list(map(Q, roots["answers"][d]["shift"]))

        def adjust(row):
            return row[h] + sum(q * r for q, r in zip(s, row))

        radius = sum(abs(adjust(v)) * m for v, m in widths.items())
        assert radius < Q(base["bounds"][d]["radius"])
        low, high = path.sweep.b.bound(
            [adjust(row) for row in zip(*F)], path.sweep.b.enclosure()
        )
        corr = [t * s[-1] / 10**20 for t in top]
        low -= radius + max(corr)
        high += radius - min(corr)
        limits[d] = dict(
            radius=str(radius), limits_milli=[low * 1000 // 1, -((-high * 1000) // 1)]
        )

    def cost(n):
        return (
            limits["2"]["limits_milli"][1] + n * n * limits["4"]["limits_milli"][1]
        ) * 10**17 + top[1] * n**4

    rank = next(k for k in range(1, base["threshold"]) if cost(k) < 0)
    return dict(
        table_digest=sha256(tab.encode()).hexdigest(),
        digest=sha256(data.encode()).hexdigest(),
        active=sum(x[2] for x in rows),
        single_millionths=sum(x[0] for x in rows),
        joint_millionths=sum(x[1] for x in rows),
        limits=limits,
        threshold=rank,
        scaled_upper=cost(rank),
    )


if __name__ == "__main__":
    p, F = path.sweep.b.terms()
    tab = table()
    print(json.dumps(receipt(generate(sys.argv[1], p, tab), p, F, tab), indent=2))
