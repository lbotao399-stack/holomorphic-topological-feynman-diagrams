"""Second-order obstruction in the full relative jet complex."""

import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path

from band import weight, weyl
from descendants import three
from operators import (
    N,
    cartan,
    graviton,
    primary_at,
)


def decode(s):
    letters = s.rstrip("+-")
    mask = sum(1 << (int(i) - 1) for i in letters[:-1] if i != "0")
    return N.lid(mask, s.count("+"), s.count("-"), "ehf".index(letters[-1]))


def jets(key):
    return tuple(sorted(N.LP[x] + N.LQ[x] for x in key if N.LP[x] + N.LQ[x]))


@cache
def table():
    a = []
    with Path(__file__).with_name("second.tsv").open() as f:
        rows = csv.reader(f, delimiter="\t")
        assert next(rows) == ["word", *[f"m^{i}" for i in range(6)]]
        for word, *p in rows:
            k = tuple(map(decode, word.split()))
            assert N.ksort(k) == (1, k)
            assert all(N.LJ[x] for x in k)
            assert len(k) <= (12 if jets(k) == (1, 1) else 14)
            assert all(abs(x - cartan) > 1 for x in k)
            assert weight(k) == (0, -2, 0)
            assert tuple(sum(1 - (N.LJ[x] >> i & 1) for x in k) for i in range(3)) == (
                5,
                5,
                3,
            )
            assert jets(k) in ((1, 1), (1, 1, 2), (1, 1, 1, 1))
            assert sum(N.LP[x] for x in k) == sum(N.LQ[x] for x in k)
            assert len(p) == 6
            a.append((k, tuple(map(int, p))))
    assert len(a) == len(dict(a)) == 112
    return a


def probe(n):
    A = {}
    B = {}
    for m, p in table():
        v = sum(c * n**j for j, c in enumerate(p))
        if not v:
            continue
        dest = A if jets(m) == (1, 1) else B
        assert m not in dest
        dest[m] = v
    return A, B


@cache
def inputs(order):
    vals = defaultdict(list)
    if order == 0:
        for d in range(5):
            for mask, p, c in product(range(8), range(d + 1), range(3)):
                x = N.lid(mask, p, d - p, c)
                if N.is_c0(x):
                    continue
                for term, z in N.q0_letter(x, True).items():
                    vals[term].append(((x,), z))
    else:
        letters = sorted(
            N.lid(mask, p, d - p, c)
            for d in range(3)
            for mask, p, c in product(range(8), range(d + 1), range(3))
            if mask or d
        )
        for m in combinations_with_replacement(letters, 2):
            if (
                not N.ksort(m)[0]
                or sum(N.LP[x] for x in m) > 1
                or sum(N.LQ[x] for x in m) > 1
            ):
                continue
            for term, z in N.qn_mono(m, 1).items():
                vals[term].append((m, z))
    return vals


def transpose(functional, order, Y):
    """Y is the input length. Add back all ordinary h copies before merging."""
    data = inputs(order)
    out = {}
    for key, c in functional.items():
        r = Y + 1 - order - len(key)
        if r < 0:
            continue
        m = tuple(sorted(key + (cartan,) * r))
        for pair in sorted(set(combinations(m, 2))):
            if pair not in data:
                continue
            rem = list(m)
            for l in pair:
                rem.remove(l)
            rem = tuple(rem)
            s, w = N.ksort(pair + rem)
            assert w == m
            for a, z in data[pair]:
                t, u = N.ksort(a + rem)
                if not t:
                    continue
                factor = c * z * s * t
                for l, d in Counter(a).items():
                    factor *= comb(u.count(l), d)
                N.padd(out, u, factor)
    return out


def dualize(m, c):
    """Transpose variable substitution in a derivation."""
    out = {}
    for y in set(m):
        a = N.LC[y]
        for b in range(3):
            coeff = N.FST[b][c][a]
            if not coeff:
                continue
            x = y + b - a
            u = list(m)
            u[u.index(y)] = x
            s, k = N.ksort(u)
            if s:
                N.padd(out, k, coeff * s * k.count(x))
    return out


def orbit(row):
    out = {}
    for m, v in row.items():
        a = m.count(cartan - 1)
        b = m.count(cartan + 1)
        k = a + b + m.count(cartan)
        w = tuple(x for x in m if abs(x - cartan) > 1)
        if not (a or b):
            N.padd(out, w, v)
            continue
        assert a + b <= 2
        # Complete the derivatives by differentiating the gauge equations.
        c = 0 if a else 2
        for y, d in dualize(w, c).items():
            if a + b == 1:
                N.padd(out, y, F(v * d * (1 - c), 2))
            else:
                for z, e in dualize(y, 2 if b else 0).items():
                    N.padd(out, z, F(v * d * e, 8 if a * b == 0 else -4))
        if a * b:
            N.padd(out, w, F(k * v, 2))
    return out


@cache
def trans_letter(y, axis, up):
    """Inverse substitution, including the coefficient on the preimage."""
    if axis == "R":
        p = N.LP[y]
        q = N.LQ[y]
        u = 1 if up else -1
        if p - u < 0 or q + u < 0:
            return None, 0
        return N.lid(N.LJ[y], p - u, q + u, N.LC[y]), q + 1 if up else p + 1
    if axis == "G":
        v = N.LC[y]
        z = v - 1 if up else v + 1
        if z < 0 or z > 2:
            return None, 0
        return y + z - v, N.FST[z][0 if up else 2][v]
    i, j = axis
    if not up:
        i, j = j, i
    k = N.LJ[y]
    if (k >> i) & 1 or not (k >> j) & 1:
        return None, 0
    z = k ^ (1 << i) ^ (1 << j)
    s = N.tsgn(1 << j, k ^ (1 << j)) * N.tsgn(1 << i, k ^ (1 << j))
    return N.lid(z, N.LP[y], N.LQ[y], N.LC[y]), s


@cache
def transpose_word(m, axis, up):
    out = {}
    for y in set(m):
        x, c = trans_letter(y, axis, up)
        if not c:
            continue
        z = list(m)
        z[z.index(y)] = x
        s, r = N.ksort(z)
        if s:
            N.padd(out, r, c * s * r.count(x))
    return out


def act(p, axis, up):
    r = {}
    for m, c in p.items():
        for k, v in transpose_word(m, axis, up).items():
            N.padd(r, k, c * v)
    return r


def simplify(p, axis, k=1):
    # Each subtraction has a raising transpose on the outside.
    # It therefore vanishes on the requested singlets.
    if not p:
        return p
    q = simplify(act(p, axis, False), axis, k + 1)
    return N.plin([(1, p), (F(-1, k * (1 + k)), act(q, axis, True))])


def residual(p, parity=None):
    # On restriction add the Weyl mirror. On the full polynomials use D_E.
    if parity is not None:
        q = {}
        for m, c in p.items():
            s, r = weyl(m, (parity + len(m)) % 2)
            N.padd(q, r, s * c)
        p = N.plin([(1, p), (1, q)])
    for axis in ["R", (0, 1)] + (["G"] if parity is None else []):
        p = simplify(p, axis)

    return p


def direct():
    # Forward action on every input found by a single-row transpose at m=1.
    # Use the actual jet operators, including all possible pair choices.
    A, B = probe(1)
    for probes, order, length in ((A, 0, 12), (B, 1, 12), (B, 0, 11), (A, 1, 13)):
        check = {}
        for k in probes:
            r = length + 1 - order - len(k)
            if r < 0:
                continue
            dest = tuple(sorted(k + (cartan,) * r))
            for m, c in transpose({k: 1}, order, length).items():
                check.setdefault(m, {})[dest] = c
        outputs = {
            tuple(sorted(k + (cartan,) * (length + 1 - order - len(k))))
            for k in probes
            if len(k) <= length + 1 - order
        }
        for m, wanted in check.items():
            full = N.qn_mono(m, 1) if order else N.q0_mono(m)
            assert {k: v for k, v in full.items() if k in outputs} == wanted
        print("forward", "A" if probes is A else "B", order, length, len(check))
    N.clear_caches()


def equations(n):
    A, B = probe(n)
    primary = transpose(A, 0, 10 + 2 * n)
    cross = transpose(B, 1, 10 + 2 * n)
    final = transpose(B, 0, 9 + 2 * n)
    first = N.plin([(1, primary), (1, cross)])
    if n == 1:
        u, v = first, final
        a, b = residual(u), residual(v)
    else:
        u, v = orbit(first), orbit(final)
        a, b = residual(u, 0), residual(v, 1)
    print(
        n,
        len(A),
        len(B),
        len(primary),
        len(cross),
        len(final),
        len(u),
        len(v),
        len(a),
        len(b),
    )
    assert not a and not b
    if n == 1:
        # This is a cancellation between two equations.
        assert residual(primary) and residual(cross)
    N.clear_caches()
    transpose_word.cache_clear()


def selected(n):
    # Four possible bare source coefficients, in the order of second.md.
    rows = ["12e 12h 3h 123f", "12e 12f 3e 123f", "12h 12f 3e 123e 123f", "12h 12f 3e"]
    for r in rows:
        s = r + " 13e 13h 13f 23e 23h 23f"
        m = tuple(map(decode, s.split()))
        assert len(m) <= 11 + 2 * n
        yield tuple(sorted(m + (cartan,) * (11 + 2 * n - len(m))))


def evaluate(n):
    A, B = probe(n)
    assert all(len(jets(m)) > 2 for m in B)
    test = transpose(A, 1, 11 + 2 * n)
    keys = list(selected(n))
    u = 12 * n * (n + 1) * (2 * n + 1)
    expected = [
        u * (n + 1) * (2 * n + 1),
        -u * (2 * n - 1),
        -u,
        u * (n + 1) * (2 * n + 1),
    ]
    assert test == dict(zip(keys, expected))
    return test


def source(n):
    # Direct use of the ordered primary with both graviton factors.
    v = three(primary_at(n))
    for _ in range(2):
        v = N.pmul(v, graviton(2))
    m = 2560 * 4**n * (n + 3) * (2 * n + 5)
    assert [v.get(k, 0) for k in selected(n)] == [-2 * m, m, -m, 0]
    result = sum(c * v.get(k, 0) for k, c in evaluate(n).items())
    assert result == -122880 * 4**n * n**2 * (n + 1) * (n + 2) * (n + 3) * (
        2 * n + 1
    ) * (2 * n + 5)
    print(n, len(v), result)
    N.clear_caches()


def main():
    print(
        "probe counts by derivative partition",
        sorted(Counter(jets(m) for m, p in table()).items()),
    )
    direct()
    print("m, A, B, A Q0, B Q1, B Q0, before reductions (2), residuals (2)")
    # The rows are polynomial in m of degree at most 5+2 for m>=2.
    # At m=1 stay in all three colours, with no orbit restriction.
    for n in range(1, 10):
        equations(n)
    print("m, source terms, A Q1 on the dressed triple translate")
    # Degree <= 2+1 after removing the scalar 4^m at the selected
    # coefficients. Include the first two excitations separately.
    for n in range(1, 7):
        source(n)
    for n in range(7, 10):
        evaluate(n)
    print("length 13, classical, rank d1, rank d2, permanent")
    out = 8 * comb(6, 3), 8 * (1 + 3), 8 * comb(4, 2), 8 * comb(5, 2)
    assert out[0] == sum(out[1:])
    print(*out)


if __name__ == "__main__":
    main()
