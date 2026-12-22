"""Highest-weight and free Lie action kernels for 2 to 5 derived generators."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from subprocess import check_output

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from shear8 import scalar
from straighten import partitions

p = 1009


@cache
def inv(x):
    return pow(x, -1, p)


@cache
def expand(w):
    if len(w) == 1:
        return [(w, 1)]
    return [
        (a, b) for v, s in expand(w[1:]) for a, b in ((w[:1] + v, s), (v + w[:1], -s))
    ]


@cache
def bracket(i, w):
    if i > max(w):
        return [(v + (i,), -s) for v, s in expand(w)]
    return [((i,) + w, 1)]


def words(letters, k):
    if not k:
        if not letters:
            yield ()
        return
    for i in range(len(letters) - k + 1):
        for C in combinations(letters[1:], i):
            J = letters[:1] + C
            J_, last = J[:-1], J[-1:]
            for rest in words(tuple(j for j in letters if j not in J), k - 1):
                for w in permutations(J_):
                    yield (w + last,) + rest


@cache
def allwords(t, k):
    return [
        (i, tuple(zip(col, ws)))
        for i in range(t)
        for ws in words(tuple(j for j in range(t) if j != i), k)
        for col in product((0, 1), repeat=k)
    ]


@cache
def interlace(shape):
    return tuple(
        product(*(range(shape[i + 1], shape[i] + 1) for i in range(len(shape) - 1)))
    )


@cache
def dec(GT, l):
    """Gelfand–Tsetlin lowering operator E_(l+1,l)."""
    a = GT[l - 1]
    b = GT[l - 2] if l > 1 else ()
    st = []
    for j in range(l):
        if a[j] <= GT[l][j + 1] or (j < l - 1 and a[j] <= b[j]):
            continue
        h = a[j] - j
        v = prod(h - u + r for r, u in enumerate(b)) * inv(
            prod(h - u + r for r, u in enumerate(a) if r != j)
        )
        q = a[:j] + (a[j] - 1,) + a[j + 1 :]
        st.append((GT[: l - 1] + (q,) + GT[l:], v % p))
    return tuple(st)


@cache
def move(GT, j, i):
    if j == i + 1:
        return dec(GT, i)
    out = Counter()
    for v, s in move(GT, j - 1, i):
        for w, u in dec(v, j - 1):
            out[w] += s * u
    for v, s in dec(GT, j - 1):
        for w, u in move(v, j - 1, i):
            out[w] -= s * u
    return tuple((v, k % p) for v, k in out.items() if k % p)


def patterns(S, k):
    if len(S) == 2:
        if S[0] + S[1] == 14 - k and S[0] <= (9 if k < 4 else 10) and S[1] <= 4:
            yield (S,)
        return
    for b in interlace(S):
        if sum(b) >= 14 - k:
            for g in patterns(b, k):
                yield g + (S,)


def actor(i, w):
    # Nonnegative first index labels raising rows. -1 labels action rows.
    for j, (slot, v) in enumerate(w):
        if slot:
            yield i, tuple(sorted(w[:j] + ((0, v),) + w[j + 1 :])), 1
        for u, h in bracket(i, v):
            yield -1, tuple(sorted(w[:j] + ((slot, u),) + w[j + 1 :])), h


def cols(t, S, cs):
    for k in reversed(range(max(1, 2 * t - 8), t)):
        for g in patterns(S, k):
            a, b = g[0]
            for i, w in allwords(t, k):
                j = 4 - b - sum(l for l, v in w)
                if j < 0 or j > a - b:
                    continue
                G = ((a - j,),) + g
                z = Counter()
                if j:
                    z[(i, tuple(sorted(w)), ((a - j + 1,),) + g)] += j * (a - b - j + 1)
                for r, ww, s in actor(i, w):
                    z[(r, ww, G)] += s
                for h, c in enumerate(cs):
                    if not c[i]:
                        continue
                    for l in range(2):
                        for g1, s in move(G, 3 + h, 1 + l):
                            z[(-1, tuple(sorted(w + ((l, (i,)),))), g1)] -= c[i] * s
                yield {key: v % p for key, v in z.items() if v % p}


def rank(t, S, cs):
    columns = list(cols(t, S, cs))
    if not columns:
        return 0, 0
    labels = sorted({r for a in columns for r in a})
    row = {r: i for i, r in enumerate(labels)}
    data = [f"{len(labels)} {len(columns)} {p}"]
    for a in columns:
        data.append(f"{len(a)} " + " ".join(f"{row[r]} {v}" for r, v in a.items()))
    val = int(check_output([sys.argv[1]], input="\n".join(data), text=True))
    assert 0 <= val <= len(columns)
    return len(columns), val


support = [s + (0,) * 4 for s in partitions(22) if scalar(s)]
assert len(support) == 73


def shapes(t, m):
    ell = min(t, 4)
    for n in range(15 - t, 22 - 2 * t + ell + 1):
        for u in partitions(n):
            if len(u) > m:
                continue
            S = u + (0,) * (m - len(u))
            if any(all(x <= y for x, y in zip(S, v)) for v in support):
                yield S


def check(t, C):
    assert all(len(c) == t and sum(c) == 0 for c in C)
    left = set()
    for dim in range(3, len(C) + 3):
        total = mx = blocks = 0
        for S in shapes(t, dim):
            if dim == 4 and not left.intersection(interlace(S)):
                continue
            n, r = rank(t, S, C[: dim - 2])
            if not n:
                continue
            total += n
            blocks += 1
            mx = max(mx, n)
            if dim == 4 or n != r:
                print("t", t, "shape", *S, "columns", n, "rank", r, flush=True)
            if n != r:
                assert dim == 3 and len(C) == 2
                left.add(S)
        report = (blocks, total, mx, len(left) if dim == 3 else 0)
        assert (
            report
            == {
                (2, 3): (81, 162, 2, 0),
                (3, 3): (104, 1215, 15, 0),
                (4, 3): (120, 7556, 104, 10),
                (4, 4): (16, 26232, 3108, 0),
                (5, 3): (112, 35210, 820, 18),
                (5, 4): (24, 156400, 12740, 0),
            }[t, dim]
        )
        print(
            "t",
            t,
            "GL",
            dim,
            "nonempty",
            blocks,
            "columns",
            total,
            "largest",
            mx,
            "deferred",
            len(left) if dim == 3 else 0,
            flush=True,
        )


if __name__ == "__main__":
    check(2, [(1, -1)])
    check(3, [(1, 3, -4)])
    check(4, [(1, 3, 9, -13), (5, -2, 1, -4)])
    check(5, [(1, 3, 9, -13, 0), (5, -2, 1, -4, 0)])
