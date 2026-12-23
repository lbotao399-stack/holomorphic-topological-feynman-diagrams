"""Relative plane tests at degree 11, weight 60 via Hamiltonians preserving a line foliation."""

import os
import shlex
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


def comp(n, d):
    if d == 0:
        if n == 0:
            yield ()
    elif d == 1:
        if n >= 0:
            yield (n,)
    else:
        for i in range(n + 1):
            for a in comp(n - i, d - 1):
                yield (i,) + a


def systems(m, b, t):
    """Separate collision blocks, preserving alternating horizontal tails."""
    r = b + t
    u = 30 + t
    for f in product(*(range(k + 1) for k in range(m))):
        if sum(k == i for k, i in enumerate(f)) != b:
            continue
        a = []
        gs = []
        for i, j in enumerate(f):
            if i == j:
                gs.append([])
                a.append(len(gs) - 1)
            else:
                a.append(a[j])
            gs[a[-1]].append(i)
        cnt = [len(g) for g in gs]
        powers = [2 * n for n in cnt] + [0] * t
        edges = [[0] * r for _ in range(r)]
        for i in range(m):
            j = f[i]
            for q in range(i):
                if i != j and q < j:
                    continue
                x, y = a[i], a[q]
                if x == y:
                    powers[x] -= 1
                else:
                    edges[x][y] += 1
                    edges[y][x] += 1
        for i, n in enumerate(cnt):
            powers[i] += n - 1
            for j in range(b, r):
                edges[i][j] = edges[j][i] = n
        lam = sum(powers) - sum(map(sum, edges)) // 2 + u - (m - b)
        active = [j for j, n in enumerate(cnt) if n > 1]
        for c in comp(u - (m - b), len(active)):
            v = powers[:]
            for i, p in zip(active, c):
                v[i] += p
            idx = sorted(
                range(b), key=lambda i: (-v[i], sum(edges[i]), sorted(edges[i]))
            ) + list(range(b, r))
            multiplicity = prod(
                comb(k + cnt[i] - 2, cnt[i] - 2) for i, k in zip(active, c, strict=True)
            )
            assert sum(v) - sum(map(sum, edges)) // 2 == lam
            yield (
                multiplicity,
                (
                    lam,
                    tuple(v[i] for i in idx),
                    tuple(edges[i][j] for i, j in combinations(idx, 2)),
                ),
            )


p = 251


# Loading with runpy and rational=True computes the transfer over Q.
if globals().get("rational", False):
    def residue(x):
        return x

    def inverse(x):
        return Fraction(1, x)
else:
    def residue(x):
        return x % p

    def inverse(x):
        return pow(x, -1, p)


@cache
def words(q, k, lo=1):
    if q == 0:
        return ((),) if k == 0 else ()
    return tuple(
        (a,) + w
        for a in range(lo, (k - q * (q - 1) // 2) // q + 1)
        for w in words(q - 1, k - a, a + 1)
    )


def insert(v, a, c):
    m = residue(v.get(a, 0) + c)
    if m:
        v[a] = m
    elif a in v:
        del v[a]


def sub(v, w, c):
    for a, b in w.items():
        insert(v, a, b * c)


def bracket(u):
    v = {}
    for i, j in combinations(range(len(u)), 2):
        d = u[i] + u[j]
        a = u[:i] + u[i + 1 : j] + u[j + 1 :]
        if d in a:
            continue
        s = sum(x < d for x in a)
        b = a[:s] + (d,) + a[s:]
        insert(v, b, (u[j] - u[i]) * (-1) ** (i + j + 1 + s))
    return v


def gauss(seq):
    piv = {}
    ker = []
    for w in seq:
        y = bracket(w)
        g = {w: 1}
        while y:
            k = min(y)
            f = y[k]
            if k not in piv:
                u = inverse(f)
                piv[k] = (
                    {a: residue(b * u) for a, b in y.items()},
                    {a: residue(b * u) for a, b in g.items()},
                )
                break
            z, h = piv[k]
            sub(y, z, -f)
            sub(g, h, -f)
        if not y:
            ker.append(g)
    return piv, ker


@cache
def solve(q, k):
    return gauss(words(q, k))


@cache
def hom(q, k):
    piv, _ = solve(q + 1, k)
    _, ker = solve(q, k)
    piv = piv.copy()
    cys = []
    for v in ker:
        y = v.copy()
        while y:
            t = min(y)
            f = y[t]
            if t not in piv:
                u = inverse(f)
                cys.append({a: residue(b * u) for a, b in y.items()})
                piv[t] = (cys[-1], {None: 1})
                break
            sub(y, piv[t][0], -f)
    assert len(cys) == int(k in {q * (3 * q - 1) // 2, q * (3 * q + 1) // 2}), (q, k)
    return cys[0] if cys else {}, piv


@cache
def retract(w):
    """Return h on bracket boundaries and the projection, keyed by None."""
    _, piv = hom(len(w), sum(w))
    x = {w: 1}

    z = bracket(w)
    base = solve(len(w), sum(w))[0]
    while z:
        t = min(z)
        a, b = base[t]
        val = -z[t]
        sub(x, b, val)
        sub(z, a, val)
    y = {}
    while x:
        t = min(x)
        if t not in piv:
            raise ValueError((t, w))
        a, b = piv[t]
        f = x[t]
        sub(x, a, -f)
        sub(y, b, f)
    return y


@cache
def pbw(u):
    for i in range(len(u) - 1):
        a, b = u[i : i + 2]
        if a > b:
            z = dict(pbw(u[:i] + (b, a) + u[i + 2 :]))
            sub(z, pbw(u[:i] + (a + b,) + u[i + 2 :]), b - a)
            return z
    return {u: 1}


@cache
def operators(q, k):
    """Transferred action on positive Witt homology, written in PBW order."""
    out = {}
    pre = {k: {(): hom(q, k)[0]}}
    for m in range(k, -1, -1):
        if m not in pre:
            continue
        for w, n in pre.pop(m).items():
            for basis, coeff in n.items():
                for i, a in enumerate(basis):
                    new = basis[:i] + basis[i + 1 :]
                    h = retract(new)
                    if not h:
                        continue
                    for term, s in pbw((a,) + w).items():
                        z = s * coeff * (-1) ** i
                        if None in h:
                            insert(out.setdefault(m - a, {}), term, z * h[None])
                        if len(h) > int(None in h):
                            b = pre.setdefault(m - a, {}).setdefault(term, {})
                            for u, v in h.items():
                                if u is not None:
                                    insert(b, u, -v * z)
    return out


def gon(q):
    return sorted({q * (3 * q - 1) // 2, q * (3 * q + 1) // 2})


def compose(q, k):
    r = {}
    for a, m in operators(q, k).items():
        for b, n in operators(q - 1, a).items():
            for u, c in m.items():
                for v, t in n.items():
                    sub(r.setdefault(b, {}), pbw(v + u), c * t)
    assert all(not v for v in r.values()), r


def generate(tt):
    # The pure Witt calculation is checked in the actual range over the test field.
    for k in range(41):
        for q in range(9):
            hom(q, k)
    ops = []
    for q in range(1, 5):
        for k in gon(q):
            if 1 < q < 4:
                compose(q, k)
            for a, poly in operators(q, k).items():
                for w, c in poly.items():
                    ops.append((k, a, c, len(w), *w))
    print(len(ops), file=tt)
    for x in ops:
        print(*x, file=tt)
    for m in range(2, 10):
        for r in range(1, 11 - m):
            q = 10 - m - r
            for b in range(1, min(r, m - 1) + 1):
                ss = Counter()
                for mult, key in systems(m, b, r - b):
                    ss[key] += mult
                assert ss and sum(ss.values()) < 2**62
                for L, _, _ in ss:
                    assert 0 <= L - r + 1 <= 40
                    if r > 1 and q >= 4:
                        assert L - r + 1 < 35
                print(m, r, b, len(ss), file=tt)
                for (L, x, c), mult in sorted(ss.items()):
                    print(mult, L, *x, *c, file=tt)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "ranks"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O2",
                "-std=c++20",
                str(src),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with tempfile.TemporaryFile(mode="w+") as data:
            generate(data)
            data.seek(0)
            log = subprocess.run(
                [str(exe)], stdin=data, capture_output=True, text=True, check=True
            ).stdout
    print("Positive Witt bracket ranks checked through weight 40 at", p)
    print("m r b profiles peak variables rank_in rank_out upper")
    checks = {}
    for line in log.splitlines():
        m, r, b, n, peak, dim, rank_in, rank_out, bound = map(int, line.split())
        assert r <= 10 - m and b <= min(m - 1, r)
        assert rank_in + rank_out <= dim and (bound == 0) == (dim == rank_in + rank_out)
        assert m in (3, 4) or bound == 0
        assert (m, r, b) not in checks
        checks[m, r, b] = (n, peak, bound)
        print(line)
    assert len(checks) == sum(
        min(r, m - 1) for m in range(2, 10) for r in range(1, 11 - m)
    )
    print("m profiles peak ordered upper")
    for m in range(2, 10):
        vals = [v for k, v in checks.items() if k[0] == m]
        print(
            m,
            sum(n for n, _, _ in vals),
            max(a for _, a, _ in vals),
            sum(s for _, _, s in vals),
        )


if __name__ == "__main__":
    run()
