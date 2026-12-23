"""Relative support at transverse rank three. Exact rational binary differential."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations

F = ("Y", 0, 1)
L = ("Y", 1, 1)
T = ("Y", 0, 2)
TORUS = ("A", 1, 0)


def weight(x):
    """Excess and the two compensated coordinate weights S and P."""
    g, v, w = x
    if g == "A":
        return 2 * v + 4 * w - 3, v + 4 * w - 1, -2 * v + 2 * w + 2
    if g == "D":
        return 2 * v + 4 * w - 3, v + 4 * w - 3, -2 * v + 2 * w + 1
    return 2 * v + 2 * w - 4, v + 3 * w - 4, -2 * v - w - 2


def words(target, principal=20):
    # Apart from F, L, T, negative excess is exterior and totals -7.
    # Thus inverse F has exponent at least one, leaving at most target+5.
    bound = target + 5
    if bound < 0:
        return
    pool = []
    for v in range((bound + 4) // 2 + 1):
        for w in range((bound + 4) // 2 + 1):
            for g in "ADY":
                x = g, v, w
                if x == TORUS or (g == "Y" and (w == 0 or v + w <= 2)):
                    continue
                e, s, p = weight(x)
                if e <= bound:
                    pool.append((e, s, p, x))
    pool.sort()
    assert sum(min(e, 0) for e, s, p, x in pool) == -7

    def build(start, E, S, P, ext, sym):
        # F^(-b) L^r T^(-k) with b,k positive, r nonnegative.
        b, rem = divmod(target - E, 2)
        k, rs = divmod(S + b - principal, 2)
        r, rp = divmod(P + 3 * b + 4 * k, 5)
        if min(b, k) > 0 and r >= 0 and not (rem or rs or rp):
            coeff = Counter(sym)
            coeff[F] = -b
            coeff[T] = -k
            if r:
                coeff[L] = r
            full = tuple(sorted(ext)), tuple(sorted(coeff.items()))
            yield full
        for i in range(start, len(pool)):
            e, s, p, x = pool[i]
            if e > 0 and E + e > target - 2:
                break
            if x[0] == "Y":
                yield from build(i, E + e, S + s, P + p, ext, sym + (x,))
            else:
                yield from build(i + 1, E + e, S + s, P + p, ext + (x,), sym)

    yield from build(0, 0, 0, 0, (), ())


def basis(d):
    out = []
    for b in range(0, (25 - d + 5) // 2 + 1, 2):
        for ext, sym in words(25 - d - 2 * b):
            assert b == 0
            terms = Counter(ext)
            terms.update(dict(sym))
            assert tuple(
                sum(m * weight(x)[i] for x, m in terms.items()) for i in range(3)
            ) == (25 - d, 20, 0)
            out.append((ext, sym))
    assert len(out) == len(set(out))
    return out


def comm(x, y):
    g, v, w = x
    j, r, s = y
    if g == j == "A":
        return ("A", v + r - 1, w + s), (w + s + 1) * (Q(r, s + 1) - Q(v, w + 1))
    if g == "A" and j == "D":
        return ("D", v + r - 1, w + s), r - Q(v * (2 * s + 1), 2 * (w + 1))
    if g == "A" and j == "Y" and w == 0:
        return ("Y", v + r - 1, s), r + v + Q(v * s, 2)
    if g == "D" and j == "Y" and w == 0 and s > 1:
        return ("Y", v + r, s - 1), Q(s)
    raise ValueError((x, y))


def val(x):
    ext, sym = x
    return len(ext), sum(v for k, v in sym)


def reorder(xs):
    if len(set(xs)) != len(xs):
        return 0, ()
    return (-1) ** sum(i > j for i, j in combinations(xs, 2)), tuple(sorted(xs))


@cache
def derivative(x):
    kind, p, s = x
    terms = []
    if kind == "Y":
        for v in range(p + 2):
            for g in "AD":
                a = (g, v, 0)
                if a == TORUS or (g == "D" and v > p):
                    continue
                y = ("Y", p - v + int(g == "A"), s + int(g == "D"))
                z, k = comm(a, y)
                assert z == x
                terms.append((a, y, -k))
    else:
        for v in range(p + 2):
            for w in range(s + 1):
                a = ("A", v, w)
                b = (kind, p + 1 - v, s - w)
                if TORUS in (a, b) or a >= b:
                    continue
                z, k = comm(a, b)
                assert z == x
                terms.append((a, b, -k))
    return terms


def differential(x):
    ext, sym = x
    col = Counter()
    for i, c in enumerate(ext):
        for a, b, v in derivative(c):
            sign, w = reorder((a, b) + ext[:i] + ext[i + 1 :])
            if sign:
                col[w, sym] += sign * (-1) ** i * v
    for c, p in sym:
        for a, y, v in derivative(c):
            sign, w = reorder((a,) + ext)
            if not sign:
                continue
            b = Counter(dict(sym))
            b[c] -= 1
            b[y] += 1
            if b[T] >= 0 or b[F] >= 0:
                continue
            col[w, tuple(sorted((k, m) for k, m in b.items() if m))] += sign * p * v
    return {k: v for k, v in col.items() if v}


def rank(columns):
    pivots = {}
    for x in columns:
        a = Counter(x)
        while a:
            i = max(a)
            if i not in pivots:
                pivots[i] = {k: Q(v) / a[i] for k, v in a.items()}
                break
            v = a[i]
            for k, c in pivots[i].items():
                a[k] -= v * c
                if not a[k]:
                    del a[k]
    return len(pivots)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    left, middle, right = [basis(d) for d in (14, 15, 16)]
    assert (len(left), len(middle), len(right)) == (699, 120, 23)
    print("degrees 14,15,16", len(left), len(middle), len(right))
    A = {x: differential(x) for x in left}
    B = {x: differential(x) for x in middle}
    for col in A.values():
        assert set(col) <= B.keys()
        check = Counter()
        for y, c in col.items():
            for z, d in B[y].items():
                check[z] += c * d
        assert all(c == 0 for c in check.values())
    for col in B.values():
        assert set(col) <= set(right)
    print("all endpoints and consecutive products checked over Q")
    print("exterior signed-symmetric | dimensions | ranks")
    total = 0
    for m, n in sorted(set(map(val, middle))):
        u, v, w = [
            [x for x in xs if val(x) == (m + i - 1, n)]
            for i, xs in enumerate((left, middle, right))
        ]
        r = rank(A[x] for x in u)
        s = rank(B[x] for x in v)
        print(m, n, "|", len(u), len(v), len(w), "|", r, s)
        assert r + s == len(v)
        total += r + s
    assert total == 120
    print("exhausted", total)


if __name__ == "__main__":
    main()
