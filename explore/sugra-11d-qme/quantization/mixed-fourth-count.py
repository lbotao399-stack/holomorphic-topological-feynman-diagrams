"""Four exterior letters. Replay the uniform reduction and the finite tests."""

import os
import subprocess
from collections import defaultdict
from functools import cache
from math import gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
g = run_path(str(here / "mixed-positive-witt.py"))
p = 251

# For each nontrivial group found in degree five, compare derivative
# degree d0 with degree 13-b by translation.
strings = {
    (12, 0): (10, 7),
    (12, 1): (3, 3),
    (13, 0): (6, 2),
    (13, 1): (3, 2),
    (14, 0): (3, 1),
    (14, 1): (0, 1),
    (15, 0): (3, 2),
}


def positions(n):
    tags, offsets = set(), set()
    cases = defaultdict(set)
    for b in range(n + 1):
        for tag, w, (a, s, alpha, parent) in g["systems"](n, b, 13 - b):
            tags.add(tag)
            offsets.add((b, tag, w))
            if len(tag[1]) == 4:
                assert tag == (0, (1,) * 4, (2,) * 4, ())
                assert n == 5 and a == 1 and s == 4 and parent == (0,)
                degrees = {6}
            else:
                degrees = possible(tag)
            for degree in degrees:
                m = degree - w
                if m >= 12:
                    cases[m, b].add(a)
    print(
        "N, position systems, assignments with offsets, exceptional pairs",
        n,
        len(tags),
        len(offsets),
        len(cases),
    )
    print("m b possible quotient counts")
    for (m, b), values in sorted(cases.items()):
        print(m, b, *sorted(values))
    return cases


@cache
def possible(tag):
    # The previous replay stops at D=30. For a few position
    # systems the same minors need further forward differences.
    q, a, b, c = tag
    if not a:
        return g["possible"](tag)
    if len(a) == 1:
        limit = max(g["gon"](q))
    else:
        suffix = q, a[1:], b[1:], tuple(((i - 1, j - 1), f) for (i, j), f in c if i)
        limit = max(possible(suffix), default=0)
    x = g["PositionTransfer"](a, b, c)
    for K in range(limit, 31):
        if sum(g["ranks"](x, q, K, 30)) == len(g["basis"](len(a), q, K)) > 0:
            break
    else:
        raise ValueError(tag)
    for start in range(K, 61):
        try:
            r, i, _ = g["certificate"](x, q, K, start) if q else (0, 0, 0)
            t, j, _ = g["certificate"](x, q + 1, K, start)
        except AssertionError:
            continue
        break
    else:
        raise ValueError(tag)
    assert r + t == len(g["basis"](len(a), q, K))
    bad = set()
    for degree in range(start):
        size = len(g["basis"](len(a), q, degree))
        rank = sum(g["ranks"](x, q, degree, degree))
        assert rank <= size
        if rank < size:
            bad.add(degree)
    print(
        q,
        a,
        tuple(map(str, b)),
        c,
        "K",
        K,
        "ranks",
        r,
        t,
        "degrees",
        i,
        j,
        "start",
        start,
        "remaining",
        sorted(bad),
    )
    x.act.cache_clear()
    x.column.cache_clear()
    return bad


def recover(a, n):
    if not a:
        return (0, 1)
    b = isqrt(n // 2)
    if a <= b:
        return (a, 1)
    if a > n - b:
        return (a - n, 1)
    r = n
    s = a
    x = 0
    y = 1
    while s > b:
        k, r0 = divmod(r, s)
        r, s = s, r0
        x, y = y, x - k * y
    if abs(y) > b or gcd(y, s) != 1:
        return None
    return s, y


def lift(pre):
    # Integer source columns, restricted to the complement of a set of
    # independently mapped middle basis vectors. Candidate cocycles
    # vanish on those deleted vectors.
    with pre.with_suffix(".mat").open() as mat:
        width, rout, rin, nh = map(int, mat.readline().split())
        deleted = set(map(int, mat.readline().split()))
        assert len(deleted) == rout and all(0 <= i < width for i in deleted)
        rows = [list(map(int, line.split())) for line in mat]
        assert len(rows) == nh
        assert all(len(row) % 2 == 0 and deleted.isdisjoint(row[::2]) for row in rows)
    vectors = {}
    with pre.with_suffix(".dig").open() as file:
        nf, k, prime = map(int, file.readline().split())
        assert prime == p and nf + rout + rin == width
        print("Quotient dimension and modular ranks", width, rout, rin, "free", nf)
        for g in range(nf):
            u = int(file.readline())
            assert u not in vectors
            a = [0] * width
            mod = 1
            for j in range(1, k + 1):
                line = file.readline()
                if u in vectors:
                    continue
                a = [
                    x + mod * y for x, y in zip(a, map(int, line.split()), strict=True)
                ]
                mod *= p
                if j % 2 and j < k:
                    continue
                den = 1
                r = []
                for x in a:
                    y = recover(x, mod)
                    if y is None:
                        break
                    den = lcm(den, y[1])
                    r.append(y)
                if len(r) != width:
                    continue
                v = [x * (den // y) for x, y in r]
                if all(
                    sum(w[i + 1] * v[w[i]] for i in range(0, len(w), 2)) == 0
                    for w in rows
                ):
                    assert v[u] == den and den % p and all(v[i] == 0 for i in deleted)
                    print(
                        "class",
                        g,
                        "pivot",
                        u,
                        "digits",
                        j,
                        "support",
                        sum(x != 0 for x in v),
                        "denominator",
                        den,
                    )
                    vectors[u] = v
            assert u in vectors
    assert all(v[j] == 0 for u, v in vectors.items() for j in vectors if u != j)
    return width, width - rout - nf


def test(exe, case, lower=0):
    text = " ".join(map(str, (*case, lower))) + "\n"
    run = subprocess.run(
        [str(exe)], input=text, text=True, capture_output=True, check=True
    )
    print(run.stdout.strip(), flush=True)
    *data, size, out, inc, h = map(int, run.stdout.split())
    assert tuple(data) == case and out + inc + h == size and h >= lower
    return size, out, inc, h


def direct(exe, pre, n, cases):
    print("N m b d maxa mode middle outgoing incoming remaining")
    lifted = 0
    for (m, b), values in sorted(cases.items()):
        d = 13 - b
        r = max(values)
        if n == 4 or r == n:
            h = 0
            if n == 5 and (m, b) in strings:
                d0, h = strings[m, b]
                assert test(exe, (n, m, b, d0, 6, 0))[-1] == h
            assert test(exe, (n, m, b, d, 6, 0), h)[-1] == h
            continue
        assert 1 <= r <= 2
        total, _, inc, h = test(exe, (n, m, b, d, r, 1))
        if h:
            size, out, _, _ = test(exe, (n, m, b, d, r, 0))
            subprocess.run(
                [str(exe), str(pre)],
                input=f"{n} {m} {b} {d} {r} 2 0\n",
                text=True,
                check=True,
            )
            width, rank = lift(pre)
            assert size + width == total and size - out - inc + rank == 0
            lifted += 1
    print("Pairs requiring integer cocycles", lifted)


@cache
def comp(n, d):
    if not d:
        return [()] if n == 0 else []
    return [(k,) + q for k in range(n + 1) for q in comp(n - k, d - 1)]


@cache
def rank(w, E):
    n = len(w)
    basis = comp(E, n)
    piv = {}
    for r in (1, 2):
        for a in comp(E - r, n):
            x = {}
            for i, v in enumerate(a):
                b = a[:i] + (v + r,) + a[i + 1 :]
                x[b] = (2 * v + (2 + w[i]) * (r + 1)) % p
            while x:
                j = max(x)
                y = x[j]
                if j not in piv:
                    z = pow(y, -1, p)
                    piv[j] = {i: x[i] * z % p for i in x}
                    break
                for u, v in piv[j].items():
                    a1 = (x.get(u, 0) - y * v) % p
                    if a1:
                        x[u] = a1
                    else:
                        x.pop(u, None)
    return len(basis) - len(piv)


def line_fields():
    print("m b T labelled factors second index sum partitions min degree max degree")
    tests = 0
    for (m, b), (top, _) in sorted(strings.items()):
        small = 13 - b - top
        for T in range(15, 2 * m - 7, 2):
            L = m - (T + 7) // 2
            W = T - 7 + b
            weights = [w for w in comp(W, L) if tuple(sorted(w)) == w and w[0]]
            print(m, b, T, L, W, len(weights), small, 13 - b)
            for E in range(small, 14 - b):
                for w in weights:
                    assert rank(w, E) == 0
                    tests += 1
    print("All line-field tests passed", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    cases = {n: positions(n) for n in (4, 5)}
    assert len(cases[4]) == 7 and strings.keys() <= cases[5].keys()
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "ranks"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                str(here / "mixed-fourth-count.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for n in (4, 5):
            direct(exe, Path(tmp) / "witness", n, cases[n])
    line_fields()
