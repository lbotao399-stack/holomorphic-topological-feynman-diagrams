"""Variable shifts and slopes in clipped coefficient modules."""

import gc
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random
from runpy import run_path

from flint import fmpq_mat, fmpq_mpoly_ctx

here = Path(__file__).resolve().parent
prior = run_path(str(here.parent / "plane-ten" / "fixed.py"))
Tr, x, z, inter = (prior[k] for k in ("Transfer", "x", "z", "inter"))
ctx = fmpq_mpoly_ctx.get(["A", "g", "C"] if globals().get("trivariate") else ["A", "g"])
A, G = ctx.gens()[:2]
zero = ctx.constant(0)
one = ctx.constant(1)
rem = z["remainder"]


class Transfer(Tr):
    def go(self, k, v, w):
        if not w:
            return {v: one}
        j = w[-1]
        out = {}
        for u, t, r in self.act(v, j):
            h = t + r * (G - 2 * A + 1 - self.b[0] - k - sum(v))
            if h:
                for vv, p in self.go(k - j, u, w[:-1]).items():
                    out[vv] = out.get(vv, 0) + h * p
        return out

    def column(self, q, key):
        k, v = key
        out = {}
        for target, terms in inter(q)[k].items():
            for word, c in terms:
                for u, p in self.go(k, v, word).items():
                    out[target, u] = out.get((target, u), 0) + c * p
        return {w: h for w, h in out.items() if h}


def reduced(f, q, K):
    piv = {}
    rest = []
    rows = f.basis(q - 1, K)

    def remove(r, k):
        a = r[k]
        for w, x in piv[k].items():
            v = r.get(w, 0) - a * x
            if v:
                r[w] = v
            else:
                r.pop(w, None)

    for col in f.basis(q, K):
        r = f.column(q, col).copy()
        while r:
            k = max(r, key=lambda u: (rem(u), u))
            if rem(k) < rem(col):
                break
            if k in piv:
                remove(r, k)
            else:
                assert r[k].is_constant()
                piv[k] = {w: c / r[k] for w, c in r.items()}
                r = None
                break
        if r is not None:
            rest.append((col, r))
    rr = [r for r in rows if r not in piv]
    for _, r in rest:
        for k in sorted(piv, key=lambda u: (rem(u), u), reverse=True):
            if k in r:
                remove(r, k)
    mat = [[r.get(w, zero) for _, r in rest] for w in rr]
    return len(piv), mat


def minor(m, r, c):
    a = [[m[i][j] for j in c] for i in r]
    n = len(a)
    h = one
    sign = 1
    for i in range(n - 1):
        if not a[i][i]:
            k = next((k for k in range(i + 1, n) if a[k][i]), None)
            if k is None:
                return zero
            a[i], a[k] = a[k], a[i]
            sign *= -1
        for k in range(i + 1, n):
            for j in range(i + 1, n):
                a[k][j] = (a[k][j] * a[i][i] - a[k][i] * a[i][j]) / h
        h = a[i][i]
    return a[-1][-1] * sign if n else one


def pivs(mat):
    rr, n = mat.rref()
    return [next(j for j in range(mat.ncols()) if rr[i, j]) for i in range(n)]


def choices(m, seed=0, sample=(-21, 17), N=7):
    a = fmpq_mat([[h(*sample) for h in row] for row in m])
    r = pivs(a.transpose())
    c = pivs(a)
    rng = Random(seed)
    h = len(r)
    rs = [r]
    cs = [c]
    for seq, n in [(rs, len(m)), (cs, len(m[0]))]:
        a0 = a if seq is rs else a.transpose()
        ids = c if seq is rs else r
        for _ in range(35):
            if len(seq) >= N or n == h:
                break
            order = list(range(n))
            rng.shuffle(order)
            t = pivs(fmpq_mat([[a0[i, j] for i in order] for j in ids]))
            row = sorted(order[i] for i in t)
            assert len(row) == h
            if row not in seq:
                seq.append(row)
    return rs, cs


def monic(p):
    return p / p.leading_coefficient()


def gcdlist(seq):
    h = zero
    for p in seq:
        h = h.gcd(p)
        if h.is_constant() and h:
            break
    return h


def roots(p):
    assert p
    for f, _e in p.factor()[1]:
        if f.total_degree() == 1:
            n = -f(0, 0) / f.leading_coefficient()
            if n.denominator == 1:
                yield int(n)


def exclude(seq, gmin, amax):
    if any(h.is_constant() and h for h in seq):
        return ()
    seq = sorted(seq, key=lambda t: t.total_degree())
    common = gcdlist(seq[0].resultant(h, "A") for h in seq[1:])
    assert common
    vals = set()
    for v in roots(common):
        if v < gmin:
            continue
        h = gcdlist(p.subs({"g": v}) for p in seq)
        assert h
        for t in roots(h):
            if t <= amax:
                assert v - 2 * t < 24, (t, v)
                vals.add((t, v))
    return tuple(sorted(vals))


def check(m, gmin, amax, **kwargs):
    rs, cs = choices(m, **kwargs)
    size = len(rs[0])
    assert size > 0
    rr = [monic(minor(m, r, cs[0])) for r in rs]
    cc = [rr[0]] + [monic(minor(m, rs[0], c)) for c in cs[1:]]
    a = gcdlist(rr)
    b = gcdlist(cc)
    assert monic(a * b) == rr[0]
    return (
        size,
        exclude([p / a for p in rr], gmin, amax),
        exclude([p / b for p in cc], gmin, amax),
    )


def cases():
    # The numerical first shift is absorbed in g.
    yield (2, (A, 1, 1), (0, 4, 4), (2, 2), 24, False, -6, -4)
    yield (0, (A, 1, 1, 1, 1), (0, 4, 4, 4, 4), (2,) * 4, 12, False, -12, -4)
    for f in (2, 3):
        for s, K in enumerate((18, 13, 8), 1):
            yield (
                3 - s,
                (A,) + (1,) * s,
                (0,) + (5,) * s,
                (f,) * s,
                K,
                False,
                -(6 - f) * s,
                -1 - f,
            )
    for f, y in product((1, 2), repeat=2):
        for s, K in enumerate((23, 14, 9)):
            mix = tuple((0, j, 1) for j in range(1, s + 1))
            yield (
                2 - s,
                (A, -1) + (1,) * s,
                (0, y + f + s) + (5,) * s,
                (f,) + (2,) * s,
                K,
                True,
                1 - y - 4 * s,
                -3,
                mix,
            )
    for f in (2, 3, 4):
        for s, K in [(1, 11), (2, 7)]:
            yield (
                2 - s,
                (A,) + (1,) * s,
                (0,) + (6,) * s,
                (f,) * s,
                K,
                False,
                -(7 - f) * s,
                2 - 3 * f + f * (f - 1) // 2,
            )
    for f in (2, 3):
        for v, y in product(range(1, f + 1), range(1, 6 - f)):
            for s, K in [(0, 12), (1, 7)]:
                yield (
                    1 - s,
                    (A, -1) + (1,) * s,
                    (0, v + y + s) + (6,) * s,
                    (v,) + (f,) * s,
                    K,
                    True,
                    1 - y - (7 - f) * s,
                    -1 - f,
                    ((0, 1, 1),) if s else (),
                )
    for (r, t), (v, y) in combinations_with_replacement(product((1, 2), repeat=2), 2):
        yield (
            0,
            (A, -1, -1),
            (0, r + t + 1, v + y + 1),
            (r, v),
            7,
            True,
            1 - t - y,
            -3,
            ((0, 1, 1),),
        )


def test(job, **kwargs):
    q, a, b, c, K, ordered, gmin, amax, *extra = job
    f = Transfer(a, b, c, ordered, *extra)
    n = len(f.basis(q, K))
    total = 0
    data = []
    for j in range(max(1, q), q + 2):
        k, m = reduced(f, j, K)
        h, v, w = check(m, gmin, amax, **kwargs)
        total += k + h
        data.append((k, h, v, w))
    assert total == n
    print(q, a, b, c, K, gmin, amax, n, *data, flush=True)
    del f
    gc.collect()


def small_triples():
    for f, y in product((2, 3), repeat=2):
        for u in range(4, 22):
            yield (1, (A, 1 - u), (0, f + y), (f,), 11, False, u - y - 1, 1 - u)
            yield (
                0,
                (A, 1 - u, 1),
                (0, f + y + 2, 6),
                (f, 2),
                7,
                True,
                u - y - 6,
                1 - u,
                ((0, 1, 2),),
            )


def entry(words, a, n, k):
    v = zero
    for w, x0 in words:
        h = n - k
        for j in reversed(w):
            x0 *= h + (j + 1) * a
            h += j
        v += x0
    return v


def one_variable():
    cols = run_path(str(here.parent / "plane-ten" / "pbw.py"))["columns"]()
    h = entry(cols[51][40].items(), -1, G, 51)
    assert sorted(roots(h)) == [1, 2, 3, 6, 8, 13, 16, 23, 27, 41, 58]
    print("51 to 40 at slope -1, integral roots in N", sorted(roots(h)))
    seq = [
        entry(cols[k][t].items(), A, G - 2 * A + 1, k)
        for k in (35, 40)
        for t in (26, 22)
    ]
    print(
        "35 and 40 to 22 and 26, possible pairs for A at most -4 and g nonnegative",
        exclude(seq, 0, -4),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    one_variable()
    print(
        "q slopes shifts cross K gmin Amax dimension then (constant rank, further rank, excluded low pairs in rows and columns)"
    )
    for i, p in enumerate(cases()):
        if i == 0:
            test(p, seed=3, N=10)
        elif i < 20 and p[0] == 2 and p[1][1] == -1:
            test(p, seed=3, N=11)
        elif i < 20:
            test(p)
        else:
            test(p, N=14, seed=1)
    print("Three pairs with smallest coefficient below 22")
    for p in small_triples():
        test(p, N=11, seed=1)
