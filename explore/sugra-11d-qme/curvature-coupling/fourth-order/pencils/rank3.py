"""Rank-three restriction in the first-pencil support calculation.

Use Python 3. The surrounding proof is in RANK3.md.
Commuting Y letters encode odd closed two-forms. A,D,C are exterior.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial

P = 1009
C = ("D", 1, 0)
L = ("Y", 1, 1)


def opts(limit=20):
    for v, w in product(range(limit + 1), repeat=2):
        e = 2 * (v + w) - 4
        if 0 < e <= limit and w >= 1:
            yield ("Y", v, w), e, w - v, w - 2, False
        e = 2 * v + 4 * w - 3
        if 0 < e <= limit:
            yield ("A", v, w), e, 2 - v, 2 * w, True
            yield ("D", v, w), e, -v, 2 * w - 1, True


def rows(d):
    options = sorted(opts(), key=lambda t: t[1])

    @lru_cache(None)
    def words(E, delta, R, start=0):
        if E == 0:
            return [((), -R)] if delta == 0 and R <= 0 else []
        if E < 0 or 2 * delta > 3 * E + 2 or R > E + 2:
            return []
        res = []
        for i in range(start, len(options)):
            letter, e, d, h, ext = options[i]
            if e > E:
                break
            for tail, r in words(E - e, delta - d, R - h, i + ext):
                res.append(((letter,) + tail, r))
        return res

    for b, jy, jz, u, c, k in product(
        range(11), range(2), range(2), range(4), range(2), range(1, 14)
    ):
        j = jy + jz
        for bx in range(b + 1):
            for bz in range(b - bx + 1):
                by = b - bx - bz
                spin = int(u in (1, 2))
                multiplicity = sum(
                    abs(i - l) <= spin <= i + l
                    for i in range(bx, -1, -2)
                    for l in range(by, -1, -2)
                )
                if not multiplicity:
                    continue
                E = 31 - d - 2 * b - 3 * j + u + c
                delta = d - 6 + 2 * k + 2 * b - bx - bz + c + 2 * jz
                for word, r in words(E, delta, 10 - jy + c - bz):
                    assert multiplicity == 1 and bx + by <= 2
                    yield b, j, u, c, k, bx, bz, jz, r, tuple(sorted(word))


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


def bracket_table():
    out = defaultdict(list)
    letters = sorted([x[0] for x in opts(22)] + [C])
    for x, y in combinations(letters, 2):
        dst, coeff = comm(x, y)
        if coeff % P:
            out[dst].append((x, y, -coeff))
    return out


table = bracket_table()


def reorder(word):
    ext = [x for x in word if x[0] != "Y"]
    if len(ext) != len(set(ext)):
        return 0, None
    swaps = sum(a > b for i, a in enumerate(ext) for b in ext[i + 1 :])
    return (-1) ** swaps, tuple(sorted(word))


@lru_cache(None)
def bracket(word):
    out = defaultdict(int)
    exterior = 0
    for i, x in enumerate(word):
        for a, b, v in table[x]:
            sign, key = reorder(word[:i] + (a, b) + word[i + 1 :])
            if sign:
                out[key] += (-1) ** exterior * sign * v
        exterior += x[0] != "Y"
    return {k: v % P for k, v in out.items() if v % P}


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


@lru_cache(None)
def lists(length, amax, bsum):
    if length == 0:
        return [((), 0)] if bsum == 0 else []
    if length > bsum or amax < 0:
        return []
    out = []
    for s in range(1, bsum - length + 2):
        for a in range(1 if s == 1 else int(s == 2), amax + 1):
            for tail, u in lists(length - 1, amax - a, bsum - s):
                out.append(((("Y", a, s),) + tail, a + u))
    return out


@lru_cache(None)
def corrections(letter):
    X, p, s = letter
    answer = defaultdict(int)
    if X != "Y":
        for v in range(1, p):
            for h in range(1, p - v + 1):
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


def differential(row, leading):
    # t^{-k} is held fixed. C=z d_y, so on this graded piece C(l)=0.
    b, j, u, c, k, bx, bz, jz, r, word = row
    jy = j - jz
    full = tuple(sorted(word + (C,) * c))
    out = defaultdict(int)

    def emit(h, val, new_r=r, z=jz, y=jy, tx=bx, tu=u):
        sign, key = reorder(h)
        if not sign:
            return
        c0 = int(C in key)
        plain = tuple(x for x in key if x != C)
        shift = j - z - y
        out[b + shift, y + z, tu, c0, k, tx, bz + shift, z, new_r, plain] += val * sign

    for new, v in bracket(full).items():
        emit(new, v)
    if jz and not jy:
        emit((C,) + full, -1, z=0, y=1)
    sign = (-1) ** sum(x[0] != "Y" for x in full)
    if jz:
        emit(full, sign * (-1) ** jy, new_r=r + 1, z=0)
    # The only T contribution with a partner in these three degrees is
    # the nonzero determinant contraction (u=1,Y_mixed) -> (u=2,X).
    if b - bz == 1 and not bx and u == 1:
        emit(full, 1, tx=1, tu=2)
    exterior = 0
    for i, (kind, v, w) in enumerate(full):
        if kind == "Y" and w == 1:
            others = full[:i] + full[i + 1 :]
            emit((("A", v, 0),) + others, -1 - ratio(3 * v, 2), new_r=r + 1)
        if not leading:
            for repl, value in corrections((kind, v, w)).items():
                others = full[:i] + tuple(x for x in repl if x != L) + full[i + 1 :]
                emit(others, (-1) ** exterior * value, new_r=r + repl.count(L))
        exterior += kind != "Y"
    return {key: v % P for key, v in out.items() if v % P}


def block(row):
    b, j, u, _c, k, _bx, _bz, _jz, _r, _w = row
    return b + j, (u if b + j == 0 else -1), k


def main():
    samples = [sorted(rows(d)) for d in (16, 17, 18)]
    print("raw dimensions", *(len(s) for s in samples))
    print(
        "fixed q, T count (ignored for q>0), pole: source,middle,target; in,out; residual"
    )
    total = 0
    for group in sorted(set(map(block, samples[1]))):
        q, _u, _k = group
        src, mid, dst = [
            [row for row in level if block(row) == group] for level in samples
        ]
        target = set(dst)
        incoming = {row: differential(row, leading=bool(q)) for row in src}
        outgoing = {row: differential(row, leading=bool(q)) for row in mid}
        for row, col in outgoing.items():
            assert set(col) <= target, (row, set(col) - target)
        for row, col in incoming.items():
            assert set(col) <= outgoing.keys(), (row, set(col) - outgoing.keys())
            check = defaultdict(int)
            for nxt, v in col.items():
                for end, coeff in outgoing[nxt].items():
                    check[end] += coeff * v
            assert all(v % P == 0 for v in check.values()), (row, check)
        first = len(echelon(incoming.values()))
        second = len(echelon(outgoing.values()))
        residual = len(mid) - first - second
        print(group, (len(src), len(mid), len(dst)), (first, second), residual)
        assert residual == 0
        total += len(mid)
    assert total == len(samples[1])
    print("all", total, "middle entries exhausted modulo", P)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    main()
