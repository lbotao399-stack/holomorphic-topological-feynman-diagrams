"""Restriction across the unmixed rank-two orbit. See CROSSING.md."""

import os
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

P = 1009


def mod(x):
    return x.numerator * pow(x.denominator, -1, P) % P


# H denotes a horizontal vector, T a vertical Hamiltonian,
# B a potential coefficient, K an angular coefficient.
# The last two indices are q,0 for H,K and the exponents of y,t for T,B.
def cost(h):
    a, p, l, m = h
    return p + (2 * l - 1 if a == "H" else l + m - 2)


def orderkey(h):
    return h[0], h[1], h[2] + h[3], h[2]


def label(V):
    return sum(l - m for a, p, l, m in V if a not in ("H", "K"))


def letter(a, p, k):
    return (
        ((a, p, k, 0),)
        if a in ("H", "K")
        else tuple((a, p, i, k - i) for i in range(k + 1))
    )


@lru_cache(None)
def vectors(M, d):
    return sorted(
        [
            (a, p, k)
            for a, p, k in product(("H", "T"), range(d + 1), range(M + 3))
            if k >= (a == "T")
            and (0 < cost((a, p, k, 0)) <= M or (a, p, k) == ("T", 1, 1))
        ],
        key=lambda v: cost((*v, 0)),
    )


@lru_cache(None)
def params(M, d):
    return sorted(
        [
            ("B", p, k)
            for p in range(d + 1)
            for k in range(1, M + 3)
            if 0 < p + k - 2 <= M or (p, k) == (1, 1)
        ],
        key=lambda v: cost((*v, 0)),
    )


def choices(options, n, M, d, start=0):
    if not M and not d and (n is None or not n):
        yield ()
        return
    if n == 0:
        return
    for i in range(start, len(options)):
        z = options[i]
        p = z[1]
        w = cost((*z, 0))
        if w > M:
            break
        if p > d:
            continue
        for rest in choices(options, None if n is None else n - 1, M - w, d - p, i):
            yield (z,) + rest


# Fix the cost M, doublet weight i, and number k of scalar ghosts.
# Use the two character equations before expanding y,t weights.
def shapes(M, i, k):
    d = M - 10 + k
    if d < 0:
        return
    L = vectors(M, d)
    for v in combinations_with_replacement(L, k):
        w = M - sum(cost((*x, 0)) for x in v)
        h = M - 10 + sum(x[0] == "H" for x in v) - sum(x[1] for x in v)
        if w < 0 or h < 0:
            continue
        if any(n > (1 if x[0] == "H" else x[2] + 1) for x, n in Counter(v).items()):
            continue
        for b in choices(params(w, h), None, w, h):
            r = len(b) - sum(x[2] for x in v if x[0] == "H") + M - 10 - i // 2
            if r >= 3:
                yield tuple(sorted(v)), tuple(sorted(b)), r - 3


def expand(v, odd):
    C = Counter(v)
    for b in product(
        *[
            (combinations if odd else combinations_with_replacement)(letter(*x), n)
            for x, n in C.items()
        ]
    ):
        yield sum(b, ())


# Each column uses exterior tests, symmetric coefficients, and the
# three inverse exponents minus one. The total extra pole order is n.
def columns(v, b, n, tgt):
    weights = defaultdict(list)
    for y in expand(b, False):
        weights[label(y)].append(y)
    for x in expand(v, True):
        for A in range(n + 1):
            for C in range(n + 1 - A):
                for y in weights[tgt - label(x) + 2 * A - 2 * C]:
                    yield x, y, (A, n - A - C, C)


def lower(w):
    x, y, (A, B, C) = w
    if B:
        yield (x, y, (A + 1, B - 1, C)), A + 1
    if C:
        yield (x, y, (A, B + 1, C - 1)), 2 * (B + 1)
    for j, z in enumerate((x, y)):
        for i, (a, p, l, m) in enumerate(z):
            if a in ("H", "K") or not l:
                continue
            u = (a, p, l - 1, m + 1)
            if not j and u in z:
                continue
            z1 = z[:i] + (u,) + z[i + 1 :]
            yield (
                (
                    (x, tuple(sorted(z1, key=orderkey)), (A, B, C))
                    if j
                    else (z1, y, (A, B, C))
                ),
                -(m + 1),
            )


def submulti(z, p, l, m, n=0):
    if not (p or l or m):
        if not n:
            yield ()
        return
    if not n:
        return
    for i in range(p + 1):
        for j in range(l + 1):
            for h in range(m + 1):
                if j + h < 1 or i + j + h < 2:
                    continue
                a = ("B", i, j, h)
                if z and a < z:
                    continue
                for b in submulti(a, p - i, l - j, m - h, n - 1):
                    yield (a,) + b


def fact(n):
    return 1 if n <= 1 else n * fact(n - 1)


def order(w):
    d = fact(len(w))
    for x in Counter(w).values():
        d //= fact(x)
    return d


def terms(c):
    return {i: mod(v) for i, v in c.items() if mod(v)}


@lru_cache(None)
def differential(a):
    typ, p, l, m = a
    c = Counter()
    # Brackets of vector fields, and their action on H.
    if typ == "H":
        for q, w in product(range(p + 2), range(l + 1)):
            u, v = ("H", q, w, 0), ("H", p + 1 - q, l - w, 0)
            if u < v and cost(u) > 0 and cost(v) > 0:
                c[(u, v), ()] -= (l + 1) * (F(v[1], v[2] + 1) - F(q, w + 1))
        # The horizontal correction from the constant part of U(H).
        for i in range(1, p):
            for j in range(1, p + 1 - i):
                u = ("H", p - i - j, l + 1, 0)
                for b in (0, 1):
                    v = ("T", i, b, 1 - b)
                    B = ("B", j, 1 - b, b)
                    c[(u, v), (B,)] += (l + 1) * (1 - 2 * b)
    if typ in ("B", "T"):
        for i, j, k in product(range(p + 1), range(l + 2), range(m + 2)):
            u, v = ("T", i, j, k), (typ, p - i, l + 1 - j, m + 1 - k)
            if not j + k or not v[2] + v[3]:
                continue
            if cost(u) < 1 and (i, j + k) != (1, 1):
                continue
            if cost(v) < 0:
                continue
            val = -(k * v[2] - j * v[3])
            if typ == "T":
                if u >= v or (cost(v) == 0 and (v[1], v[2] + v[3]) != (1, 1)):
                    continue
                c[(u, v), ()] += val
            else:
                c[(u,), (v,)] += val
        for q, w in product(range(p + 2), range((p + l + m + 1) // 2 + 1)):
            u = ("H", q, w, 0)
            if cost(u) < 1:
                continue
            if typ == "B":
                for b in submulti(None, p + 1 - q, l, m, w + 1):
                    c[(u,), b] -= F((p + 1) * order(b), w + 1)
            else:
                for i, j, k in product(range(1, p + 2 - q), range(l + 1), range(m + 1)):
                    v = ("T", i, j, k)
                    if not j + k or (cost(v) < 1 and (i, j + k) != (1, 1)):
                        continue
                    for b in submulti(None, p + 1 - q - i, l - j, m - k, w):
                        c[(u, v), b] -= i * order(b)
    return terms(c)


def apply(w, op):
    x, y, n = w
    for j, z in enumerate((x, y)):
        for i, u in enumerate(z):
            for (a, b), c in op(u).items():
                X = a + (x if j else x[:i] + x[i + 1 :])
                if len(set(X)) != len(X):
                    continue
                sign = sum(orderkey(u) > orderkey(v) for u, v in combinations(X, 2)) + (
                    0 if j else i
                )
                Y = list(y[:i] + y[i + 1 :] if j else y)
                N = list(n)
                for f in b:
                    if f[1] == 0 and f[2] + f[3] == 2:
                        N[f[3]] -= 1
                    else:
                        Y.append(f)
                if min(N) < 0:
                    continue
                yield (
                    (
                        tuple(sorted(X, key=orderkey)),
                        tuple(sorted(Y, key=orderkey)),
                        tuple(N),
                    ),
                    (-1) ** sign * c,
                )


@lru_cache(None)
def contraction(a, top):
    typ, p, l, m = a
    if typ != "T":
        return {}
    c = Counter()
    for r in range(p + 1):
        for q in range((p + l + m - r) // 2):
            if not top and not r + q:
                continue
            for b in submulti(None, p - r, l, m, q + 1):
                c[(("K", r, q, 0),), b] += order(b)
    return terms(c)


def subs(p, k, n):
    if not n:
        if not p and not k:
            yield ()
        return
    for i in range(p + 1):
        for w in range(max(1, 2 - i), k + 1):
            for z in subs(p - i, k - w, n - 1):
                yield (("B", i, w),) + z


def constraints(S, top):
    out = set()
    for v, b, n in S:
        for j, (typ, r, k) in enumerate(v):
            if typ != "T":
                continue
            for p in range(r + 1):
                for q in range((r + k - p) // 2):
                    if not top and not p + q:
                        continue
                    for h in subs(r - p, k, q + 1):
                        B = tuple(sorted(b + tuple(z for z in h if z != ("B", 0, 2))))
                        N = n - h.count(("B", 0, 2))
                        if N >= 0:
                            out.add(
                                (
                                    tuple(sorted(v[:j] + v[j + 1 :] + (("K", p, q),))),
                                    B,
                                    N,
                                )
                            )
    return sorted(out)


def words(S, s):
    for h in S:
        yield from columns(*h, -s)


def header(folder, k, S, s):
    raw = 0
    dim = 0
    with (folder / ("H" + str(k))).open("w") as f:
        print(len(S), file=f)
        for h in S:
            a = list(columns(*h, -s))
            b = {w: i for i, w in enumerate(columns(*h, -s - 2))}
            print(len(a), len(b), file=f)
            for w in a:
                c = Counter()
                for v, x in lower(w):
                    c[b[v]] += x
                print(len(c), *(j for z in c.items() for j in z), file=f)
            raw += len(a)
            dim += len(a) - len(b)
    return raw, dim


def free(folder, k, S, s):
    R = {
        i: j
        for i, j in (
            map(int, line.split())
            for line in (folder / ("F" + str(k))).read_text().splitlines()
        )
    }
    rows = {w: R[i] for i, w in enumerate(words(S, s)) if i in R}
    assert len(rows) == len(R)
    return rows


def shape(w):
    v, b, n = w
    return (
        tuple((a, p, l + m) for a, p, l, m in v),
        tuple((a, p, l + m) for a, p, l, m in b),
        sum(n),
    )


def arrow(folder, k, S, s, top):
    # At weights 0 and -2 use coordinates free under the lowering map.
    D = free(folder, k + 1, S[k + 1], s)
    K = free(folder, k + 3, S[k + 3], s)
    dst = set(S[k + 1])
    con = set(S[k + 3])
    with (folder / ("D" + str(k))).open("w") as f:
        for w in words(S[k], s):
            c = Counter()
            for v, x in apply(w, lambda a: contraction(a, top)):
                assert shape(v) in con
                if v in K:
                    c[-1 - K[v]] += x
            for v, x in apply(w, differential):
                assert shape(v) in dst
                if v in D:
                    c[D[v]] += x
            print(
                len(c),
                *(j % P if t else j for a in c.items() for t, j in enumerate(a)),
                file=f,
            )


def case(folder, M, i, k, s):
    S = [list(shapes(M, i, j)) for j in range(k, k + 3)]
    S.extend([constraints(S[j], M == 11) for j in (0, 1)])
    dims = [header(folder, j, h, s) for j, h in enumerate(S)]
    print(
        "M",
        M,
        "raw",
        *(d[0] for d in dims),
        "invariant",
        *(d[1] for d in dims),
        flush=True,
    )
    run([folder / "worker", "basis"], cwd=folder, check=True)
    for j in (0, 1):
        arrow(folder, j, S, s, M == 11)
    run(
        [folder / "worker", "rank", *(str(a) for d in dims for a in d)],
        cwd=folder,
        check=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as t:
        folder = Path(t)
        run(
            [
                os.getenv("CXX", "c++"),
                "-std=c++20",
                "-O3",
                Path(__file__).with_suffix(".cpp"),
                "-o",
                folder / "worker",
            ],
            check=True,
        )
        for test in [(9, 0, 1, 0), (10, 2, 1, 2), (11, 6, 0, 0)]:
            case(folder, *test)
