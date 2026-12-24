"""The full marked boundary at weight 34, with the two translations retained.

A positive token i is e_i. A negative token -i is horizontal derivative v^i.
The other two indices of a monomial are its x power and mark exponent.
"""

from functools import cache
from itertools import combinations
from math import comb

P = 251


def inv(t):
    return pow(t, -1, P)


def sg(a):
    return (-1) ** a


def put(row, key, val):
    if val % P:
        row[key] = (row.get(key, 0) + val) % P
        if not row[key]:
            del row[key]


def add(row, s, c):
    for k, v in s.items():
        put(row, k, c * v)


def emit(row, pos, a, z, val):
    if not val % P or len(set(pos)) != len(pos):
        return
    assert a >= 0 and z >= 0 and all(pos)

    def k(w):
        return w < 0, abs(w)

    sign = sg(sum(k(i) > k(j) for i, j in combinations(pos, 2)))
    put(row, (tuple(sorted(pos, key=k)), a, z), sign * val)


def d(row, mark):
    out = {}
    for (pos, a, z), val in row.items():
        assert sum(map(abs, pos)) + a + z == 20 + mark
        c = 16 + sum(i < 0 for i in pos) - mark
        for i, h in enumerate(pos):
            left = pos[:i] + pos[i + 1 :]
            if h < 0:
                emit(out, left, a - h, z, val * sg(i) * c)
            else:
                emit(out, left, a + h, z, val * sg(i) * (a - (h + 1) * (c + 2)))
                if mark:
                    emit(out, left, a, z + h, val * sg(i) * (z - 2 * (h + 1)))
                for j in range(i + 1, len(pos)):
                    w = pos[j]
                    k = w + h if w > 0 else w - h
                    f = w - h if w > 0 else h - w + 1
                    emit(
                        out,
                        (k,) + pos[:i] + pos[i + 1 : j] + pos[j + 1 :],
                        a,
                        z,
                        val * sg(i + j + 1) * f,
                    )
    return out


def powers(n, d, lo=1):
    if not n:
        yield ()
        return
    for i in range(lo, d // n + 1):
        for p in powers(n - 1, d - i, i + 1):
            yield (i,) + p


def C(j):
    for i in range(j - 3):
        for w in powers(i, 20):
            for h in powers(j - 4 - i, 20 - sum(w)):
                yield {(w + tuple(-k for k in h), 20 - sum(w) - sum(h), 0): 1}


def M10():
    # Expand each tail v^k - x v^(k-1), retaining the full monomial basis.
    for w in [0, -1, *range(1, 8)]:
        n = 4 if w else 5
        for v in powers(n, 21 - abs(w), 2):
            m = 21 - abs(w) - sum(v)
            for a in range(m + 1):
                row = {}
                for mask in range(1 << n):
                    h = tuple(-k + ((mask >> i) & 1) for i, k in enumerate(v))
                    emit(
                        row,
                        ((w,) if w else ()) + h,
                        a + mask.bit_count(),
                        m - a,
                        sg(mask.bit_count()),
                    )
                yield row


def solve(r, piv, u):
    while r:
        t = max(r)
        if t not in piv:
            c = inv(r[t])
            piv[t] = (
                {k: b * c % P for k, b in r.items()},
                {k: b * c % P for k, b in u.items()},
            )
            return False
        a, b = piv[t]
        v = -r[t]
        add(r, a, v)
        add(u, b, v)
    return True


@cache
def shift(pos):
    out = {((), 0, 0): 1}
    for i in pos:
        tmp = {}
        for (h, a, b), v in out.items():
            for j in range(1, abs(i) + 1):
                c = v * sg(abs(i) - j)
                if i > 0:
                    emit(tmp, h + (j,), a + i - j, b, c * comb(i + 1, j + 1))
                    emit(tmp, h + (-j,), a + i - j, b + 1, c * (i + 1) * comb(i, j))
                else:
                    emit(tmp, h + (-j,), a - i - j, b, c * comb(-i, j))
        out = tmp
    return out


def swap(row, mark=1):
    out = {}
    for (pos, a, z), v in row.items():
        c = 16 - mark + sum(i < 0 for i in pos)
        for (w, h, r), k in shift(pos).items():
            for i in range(z + 1):
                emit(out, w, h + a + z - i, i, k * v * sg(c + a + z - i) * comb(z, i))
    return out


@cache
def S(c, b, flip=0):
    return (
        sum(
            sg(i)
            * comb(c, i)
            * (c + b + 2)
            * (c + b + 3)
            * inv((i + b + 1) * (c - i + 1) * (c - i + 2 if flip else i + b + 2))
            for i in range(c + 1)
        )
        % P
    )


def J(row):
    # Input has already been alternated in the two unmarked slots.
    out = {}
    for (pos, a, z), v in row.items():
        c = 15 + sum(i < 0 for i in pos)
        U = len(pos)
        # A against the mark, then slot one against the mark.
        for i, h in enumerate(pos):
            if h < 0 and z - h >= 2:
                emit(out, (z - h - 1,) + pos[:i] + pos[i + 1 :], a, 0, v * sg(i + U))
        mult = (c + 3) * inv(c + 1) * (a - (c + 2) * z * inv(2))
        emit(out, pos, a + z - 1, 0, sg(U + 1) * v * mult)
        # Mark as anchor. A against slot one, then slots zero and one fused.
        for (w, k, b), f in shift(pos).items():
            for i, h in enumerate(w):
                if h < 0:
                    for j in range(a + 1):
                        if j - h >= 2:
                            emit(
                                out,
                                (j - h - 1,) + w[:i] + w[i + 1 :],
                                k + z + a - j,
                                0,
                                v * f * sg(c + z + i + U + a - j) * comb(a, j),
                            )
            if a <= 1:
                mult = (k + z) * S(c, b) if not a else -(S(c, b) + S(c, b, 1))
                emit(out, w, k + z + a - 1, 0, v * f * sg(z + U + 1) * inv(2) * mult)
    return out


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for j in (9, 10):
        piv = {}
        n = 0
        for row in C(j):
            ((pos, a, _z),) = row
            if (a + 16 + sum(i < 0 for i in pos)) % 2 == 0:
                continue
            n += 1
            add(row, swap(row, 0), -1)
            b = d(row, 0)
            solve(b, piv, {})
        assert (n, len(piv)) == {9: (933, 625), 10: (351, 306)}[j]
        print("Alternating degree, dimension, rank", j, n, len(piv), flush=True)
    n = sum(22 - sum(v) for v in powers(4, 21, 2))
    mat = {}
    cnt = 0
    for j, r in enumerate(M10()):
        if not solve(d(r, 1), mat, r):
            continue
        if j not in (178, 182):
            continue
        assert not d(r, 1)
        add(r, swap(r), -1)
        assert not d(r, 1)
        y = J(r)
        assert not d(y, 0)
        add(y, swap(y, 0), -1)
        assert not d(y, 0)
        if not solve(y, piv, {}):
            cnt += 1
            print("witness", j, len(r), cnt, flush=True)
    assert n == len(mat) == 109 and len(piv) == 308 and cnt == 2
    print("Preceding marked dimension and rank", n, len(mat))
    print("Combined rank", len(piv), "remaining", 933 - 625 - len(piv))


if __name__ == "__main__":
    main()
