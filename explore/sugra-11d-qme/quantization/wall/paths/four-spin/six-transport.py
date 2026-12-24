"""Six-spinor quotient after removing the ordinary triple-bracket factors."""

import sys
from collections import Counter
from contextlib import chdir
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "twelve"))
import prepare  # isort: skip

import algebra

algebra.P = int(sys.argv[1])
assert __debug__ and algebra.P in (1009, 1013)
import build
import marked
from hooks import vert

import transport as tr

sys.path.insert(0, str(here / "labelled"))
if "--python" not in sys.argv:
    import speed
    from test import compare_hooks

    compare_hooks(algebra, marked, speed)
Labelled = run_path(str(prepare.root / "odd/sextic/transport.py"))["Labelled"]


def dual(v):
    return tuple(9 - z for z in v[::-1])


@cache
def columns(lengths):
    if not lengths:
        return {(0,) * 5}
    return {v for u in columns(lengths[:-1]) for v in vert(u, lengths[-1])}


@cache
def parts(n, minimum=2, maximum=5):
    if not n:
        return [()]
    return [
        other + (i,)
        for i in range(minimum, min(n, maximum) + 1)
        for other in parts(n - i, minimum, i)
    ]


def sixth(v):
    a, b, c, d, e = dual(v)
    p = sum(max(0, x) for x in (a, b, c, d, e))
    total = 45 - sum(v)
    if total < 6 or p - total > 6:
        return False
    return not (
        e >= 2 or d >= 3 or b >= 5 and p >= 13 or c >= 3 and (p >= 13 or total > 6)
    )


H = tr.rows()


@cache
def passive(j, s, r):
    if s + r:
        prev = passive(j, s - 1, r) if s else passive(j, 0, r - 1)
        return {v for w in prev for v in tr.previous(w, 2 if s else 4)}
    if j == 6:
        return {
            w[::-1]
            for w in combinations_with_replacement(range(16), 5)
            if sixth(w[::-1])
        }
    return {dual(v) for v in H[j] if v[0] <= 9}


@cache
def zero(c, n):
    # We keep an upper bound on the whole remaining spatial type.
    if n >= 12:
        return columns((1,) * n)
    if c == 0:
        if n == 7:
            return set()
        if n == 8:
            return columns((4, 2, 2)) | columns((4, 4)) | columns((5, 3))
        removed = (
            {(4, 3, 2, 0, 0), (4, 3, 1, 1, 0), (4, 4, 1, 0, 0)} if n == 9 else set()
        )
        return {v for v in columns((1,) * n) if v[0] <= 4} - removed
    W = set()
    for b in range(6):
        for L in parts(n - b):
            W.update(columns(L + ((b,) if b else ())))
    if c == 1:
        for u in (3, 5):
            for L in parts(n - u - 2):
                W.update(columns((u, 1, 1) + L))
        if n == 7:
            W.discard((4, 3, 0, 0, 0))
    return W


def positive(c, n):
    if c == 0 and n >= 12 and not n % 2:
        for L in parts(n - 3, 3):
            if 4 not in L and len(L) in (3, 5):
                yield "point", L, 2, columns(L)
    if c > 1:
        return
    for b in range(2 if c else 9, n - 4):
        for L in parts(n - b - 2, 3):
            if 4 in L or L.count(5) > 1 or len(L) % 2 != 1:
                continue
            if b == 2 and L == (3,):
                continue  # subtracted by E_2 B_3, including the relative jets
            if b in (2, 4):
                W = columns((b,))
            elif b == 6:
                W = {(2, 2, 1, 1, 0)}
            elif b >= 8:
                W = set().union(*(columns(M) for M in parts(b)))
            else:
                continue
            for m in L:
                W = {v for u in W for v in vert(u, m)}
            yield "line", L + (b,), 1, W


def matches(w, v, strips):
    return all(x >= y for x, y in zip(w, v)) and all(
        x <= y for x, y in zip(w[strips:], v)
    )


def candidates():
    for h in range(3, 7):
        for c in range(4):
            q = 19 - h - c
            for r in range(q // 4 + 1):
                for s in range((q - 4 * r) // 2 + 1):
                    n = q - 2 * s - 4 * r
                    if n < 7:
                        continue
                    for shift in (0, 3, 5):
                        j = h - shift
                        if j < 0:
                            continue
                        T = passive(j, s, r)
                        if not T:
                            continue
                        W = zero(c, n) & T
                        if W:
                            yield h, c, s, r, n, j, "zero", (), W
                        for kind, L, u, S in positive(c, n):
                            W = {
                                w
                                for w in T
                                if sum(w) > n and any(matches(w, v, u) for v in S)
                            }
                            if W:
                                yield h, c, s, r, n, j, kind, L, W


@cache
def marked_types(h):
    result = Counter()
    for w, n in kk[h].items():
        for m in range(1, 10 - w[-1]):
            for v, k in marked.product(w, m).items():
                if v[0] <= 9:
                    result[v] += k * n
    return result


@cache
def test(h, w):
    m = sum(w) - h - 1
    b, c = Labelled.arrows((kk, mm), m, h, w, marked_types(h)[w])
    out = b.rank(), b.nrows(), c.rank()
    assert out[0] + out[2] == out[1], (h, w, out)
    return out


def ranks():
    seen = set()
    for h, c, s, r, n, j, kind, L, W in candidates():
        assert j == h and h <= 5 and s > 0 and not r
        assert not any(higher_targets(h, s, W))
        active = set()
        for w, k in marked_types(h).items():
            if not k:
                continue
            S = {dual(w)}
            for _ in range(s - 1):
                S = {v for u in S for v in tr.previous(u, 2)}
            if S & W:
                active.add(w)
        seen.update((h, w) for w in active)
        counts = list(map(sum, zip(*(test(h, w) for w in sorted(active)))))
        print(
            h,
            c,
            s,
            n,
            kind,
            "".join(map(str, L)) or "-",
            len(W),
            len(active),
            *counts,
            flush=True,
        )
    print("distinct", len(seen), *map(sum, zip(*(test(h, w) for h, w in sorted(seen)))))


def higher_targets(h, s, W):
    for v in passive(h, 0, 0):
        if sum(dual(v)) == h:
            continue
        S = {v}
        for _ in range(s):
            S = {z for u in S for z in tr.previous(u, 2)}
        if S & W:
            yield v


with TemporaryDirectory() as tmp, chdir(tmp):
    build.reconstruct()
    kk, mm = tr.modules()
    ranks()
