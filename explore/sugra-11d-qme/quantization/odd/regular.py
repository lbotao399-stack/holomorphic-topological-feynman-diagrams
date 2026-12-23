"""Relative formal slice at the rank-three common factor, principal weight 20.

Use positive powers of the transverse Hessian parameter, including the
constant term. The only Laurent supports here are in the constant two-form.
"""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, factorial

P = 1009
F = ("Y", 0, 1)
T = ("Y", 0, 2)
L = ("Y", 1, 1)
K = ("A", 1, 0)
LOW = (("A", 0, 0), ("D", 0, 0), ("D", 1, 0))


def weights(x):
    """Excess, S minus excess, and (P_torus + 2 S)/5."""
    kind, v, w = x
    if kind == "Y":
        return 2 * (v + w) - 4, w - v, w - 2
    if kind == "A":
        return 2 * v + 4 * w - 3, 2 - v, 2 * w
    return 2 * v + 4 * w - 3, -v, 2 * w - 1


def options():
    for kind, v, w in product("ADY", range(11), range(11)):
        if kind == "Y" and w == 0:
            continue
        x = kind, v, w
        e, s, r = weights(x)
        if 0 < e <= 15:
            yield e, x, s, r


POSITIVE = sorted(options())


@cache
def words(excess, delta, needed, start):
    """Positive jets, filling remaining weights with T and L."""
    if not excess:
        if delta >= 0 and delta % 2 == 0 and needed <= 0:
            return [((T,) * (delta // 2) + (L,) * (-needed))]
        return []
    # delta on a positive jet is at least -2 times its excess.
    # Only the exterior A_01 can have last weight above its excess.
    if excess < 0 or delta < -2 * excess or needed > excess + 1:
        return []
    out = []
    for i in range(start, len(POSITIVE)):
        e, x, s, r = POSITIVE[i]
        if e > excess:
            break
        for tail in words(excess - e, delta - s, needed - r, i + int(x[0] != "Y")):
            out.append((x,) + tail)
    return out


def make_word(word, fy):
    ext = tuple(sorted(x for x in word if x[0] != "Y"))
    sym = Counter(x for x in word if x[0] == "Y")
    sym[F] = -1 - fy
    return ext, tuple(sorted(sym.items()))


def basis(d):
    out = []
    for n, fy, by in product(range(4), range(8), range(0, 8, 2)):
        for initial in combinations(LOW, n):
            target_e = 22 - d - 2 * (fy + by)
            e = target_e - sum(weights(x)[0] for x in initial)
            s = 19 - fy - target_e - sum(weights(x)[1] for x in initial)
            r = 7 - fy - sum(weights(x)[2] for x in initial)
            for word in words(e, s, r, 0):
                body = initial + word
                assert sum(weights(x)[0] for x in body) == target_e
                assert sum(weights(x)[0] + weights(x)[1] for x in body) == 19 - fy
                assert sum(weights(x)[2] for x in body) == 7 - fy
                out.append((by, make_word(body, fy)))
    assert len(set(out)) == len(out)
    return out


def ratio(a, b):
    return a * pow(b, -1, P) % P


def comm(x, y):
    X, v, w = x
    Y, r, s = y
    if X == Y == "A":
        c = (w + s + 1) * (ratio(r, s + 1) - ratio(v, w + 1))
        return ("A", v + r - 1, w + s), c
    if X == "A" and Y == "D":
        c = r - ratio(v * (2 * s + 1), 2 * (w + 1))
        return ("D", v + r - 1, w + s), c
    if X == "A" and Y == "Y" and w == 0:
        return ("Y", v + r - 1, s), r + v + ratio(v * s, 2)
    if X == "D" and Y == "Y" and w == 0 and s > 1:
        return ("Y", v + r, s - 1), s
    return None, 0


def echelon(columns):
    pivots = {}
    for col in columns:
        col = {k: v % P for k, v in col.items() if v % P}
        while col:
            key = max(col)
            if key not in pivots:
                inv = pow(col[key], -1, P)
                pivots[key] = {k: v * inv % P for k, v in col.items()}
                break
            scalar = col[key]
            for k, v in pivots[key].items():
                val = (col.get(k, 0) - scalar * v) % P
                if val:
                    col[k] = val
                elif k in col:
                    del col[k]
    return pivots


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
                if a == ("A", 1, 0) or (g == "D" and v > p):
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
                if ("A", 1, 0) in (a, b) or a >= b:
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
            if b[T] < 0 or b[F] >= 0:
                continue
            col[w, tuple(sorted((k, v) for k, v in b.items() if v))] += sign * p * v
    return {k: v % P for k, v in col.items() if v % P}


@cache
def lists(length, amax, bsum):
    if length == 0:
        return [((), 0)] if bsum == 0 else []
    if length > bsum or amax < 0:
        return []
    out = []
    for s in range(1, bsum - length + 2):
        for a in range(amax + 1):
            for tail, u in lists(length - 1, amax - a, bsum - s):
                out.append(((("Y", a, s),) + tail, a + u))
    return out


@cache
def corrections(letter):
    X, p, s = letter
    answer = Counter()
    if X != "Y":
        for v in range(p + 1):
            for h in range(p - v + 1):
                value = s + 1 if X == "A" else ratio(2 * s + 3, 2)
                answer[(("D", v, 0), (X, p - v - h, s + 1), ("Y", h, 1))] -= value
    else:
        for w in range(1, s + 1):
            f = ratio(factorial(2 * w + 1), 4**w * factorial(w) ** 2)
            for seq, a in lists(w + 1, p, s + 1):
                coeff = f * seq[-1][2]
                answer[(("D", p - a, w),) + tuple(sorted(seq))] -= coeff
            for seq, a in lists(w + 1, p + 1, s):
                v = p + 1 - a
                z = v
                y = 0
                B = 0
                for length in range(w + 1):
                    i = w - length
                    if length:
                        z += seq[length - 1][1]
                        y += seq[length - 1][2]
                        B = B * ratio((2 * i + 3) * seq[length - 1][2], 2 * (1 + y))
                    B = (B + ratio(comb(w, i) * z, 2 * (i + 1) * (1 + y))) % P
                coeff = seq[-1][1] + ratio(v, w + 1) + B * seq[-1][2]
                answer[(("A", v, w),) + tuple(sorted(seq))] -= coeff
    return {k: v % P for k, v in answer.items() if v % P}


def full(x):
    ext, sym = x
    col = Counter(differential(x))
    for i, c in enumerate(ext):
        for (a, b, y), v in corrections(c).items():
            sign, w = reorder((a, b) + ext[:i] + ext[i + 1 :])
            if sign:
                t = Counter(dict(sym))
                t[y] += 1
                if t[F] >= 0:
                    continue
                col[w, tuple(sorted((k, v) for k, v in t.items() if v))] += (
                    sign * (-1) ** i * v
                )
    for c, p in sym:
        for seq, v in corrections(c).items():
            a = seq[0]
            sign, w = reorder((a,) + ext)
            if not sign:
                continue
            t = Counter(dict(sym))
            t[c] -= 1
            t.update(seq[1:])
            if t[F] >= 0:
                continue
            col[w, tuple(sorted((k, v) for k, v in t.items() if v))] += sign * p * v
    return {k: v % P for k, v in col.items() if v % P}


def test(left, mid, right):
    incoming = {x: full(x) for x in left}
    outgoing = {x: full(x) for x in mid}
    assert len(incoming) == len(left) and len(outgoing) == len(mid)
    for col in outgoing.values():
        assert set(col) <= set(right)
    for col in incoming.values():
        assert set(col) <= outgoing.keys()
        check = Counter()
        for y, c in col.items():
            for z, d in outgoing[y].items():
                check[z] += c * d
        assert all(c % P == 0 for c in check.values())
    u = len(echelon(incoming.values()))
    v = len(echelon(outgoing.values()))
    assert u + v == len(mid)
    return u, v


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions")
    al = [basis(d) for d in [14, 15, 16]]
    print("prime", P)
    print("dimensions", *[len(xs) for xs in al])
    print("triplet poles, exterior count, source, middle, target, both ranks")
    for by, level in sorted({(b, len(x[0])) for b, x in al[1]}):
        left, mid, right = [
            [x for b, x in xs if b == by and len(x[0]) == level + i - 1]
            for i, xs in enumerate(al)
        ]
        u, v = test(left, mid, right)
        print(by, level, len(left), len(mid), len(right), u, v)


if __name__ == "__main__":
    main()
