"""Two restrictions at a rank-two pencil and the degree bounds on diagonal modes."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb


@lru_cache(None)
def words(d, s, r):
    slots = d + s
    I = r + slots
    modes = sorted((j, i) for j in range(r + 1) for i in range(I + 1))
    out = []

    def walk(seq, st, t, l):
        u = len(seq)
        if u == slots:
            if t == l == 0:
                out.append(seq)
            return
        for i in range(st, len(modes)):
            a, b = modes[i]
            if a > t:
                break
            if b > l:
                continue
            walk(seq + (modes[i],), 0 if u + 1 == d else i + int(u < d), t - a, l - b)

    walk((), 0, r, I)
    return out


def bd(seq, d):
    for a, b in combinations(range(len(seq)), 2):
        if a >= d:
            break
        j, i = seq[a]
        l, k = seq[b]
        w = (j + 1) * k - (l + 1) * i
        if not w:
            continue
        M = (j + l, i + k - 1)
        A = seq[:a] + seq[a + 1 : d]
        B = seq[d:]
        if b < d:
            A = A[: b - 1] + A[b:]
            if M in A:
                continue
            yield (
                tuple(sorted((M,) + A)) + B,
                (-1) ** (a + b + sum(T < M for T in A)) * w,
            )
        else:
            yield (
                A + tuple(sorted((M,) + B[: b - d] + B[b - d + 1 :])),
                (-1) ** (a + 1) * w,
            )


def rank(d, s, r, p=1009):
    Y = {k: i for i, k in enumerate(words(d - 1, s, r))}
    rr = {}
    for w in words(d, s, r):
        row = defaultdict(int)
        for x, n in bd(w, d):
            row[Y[x]] = (row[Y[x]] + n) % p
        q = {a: b for a, b in row.items() if b}
        while q:
            c = max(q)
            if c not in rr:
                inv = pow(q[c], -1, p)
                rr[c] = {k: v * inv % p for k, v in q.items()}
                break
            f = q[c]
            for k, v in rr[c].items():
                u = (q.get(k, 0) - v * f) % p
                if u:
                    q[k] = u
                elif k in q:
                    del q[k]
    return len(rr)


def brackets():
    # The D fields act on a monomial t^k u^l by this factor.
    def act(i, j, k, l):
        return (j + 1) * k - i * l

    count = 0
    for i, j in ((i, j) for j in range(7) for i in range(11)):
        assert (j + 1) * i - i - j * i == 0
        for l, k in ((l, k) for l in range(7 - j) for k in range(11 - i)):
            coeff = (j + 1) * k - (l + 1) * i
            for u, v in ((1, 0), (0, 1), (3, 5)):
                first = act(k, l, u, v) * act(i, j, u + k - 1, v + l)
                second = act(i, j, u, v) * act(k, l, u + i - 1, v + j)
                assert first - second == coeff * act(i + k - 1, j + l, u, v)
                count += 1
    print("D bracket tests", count)


def rows():
    print("R h sigma dimensions arity -1,0,1 ranks into and out")
    table = {
        (2, 0): [(1, 6), (14, 46), (58, 150)],
        (3, 1): [(11, 32), (113, 229), (468, 774)],
        (6, 1): [(30, 217), (698, 3022)],
        (6, 2): [(217, 647)],
    }
    for (r, h), ranks in table.items():
        d = h + 2
        for s, expected in enumerate(ranks):
            dims = [len(words(j, s, r)) for j in (d - 1, d, d + 1)]
            x = rank(d, s, r)
            y = rank(d + 1, s, r)
            print(r, h, s, *dims, x, y)
            assert (x, y) == expected
            assert x + y == dims[1]
    print("R h m q upper, polynomial degree, sign, unrestricted invariant dimension")
    for (r, h), ranks in table.items():
        for m in range(h + 1, r + 1):
            if m + comb(h + 1, 2) > r:
                continue
            for f in range(min(h + 1, 2)):
                q = r + m + 1 - f
                sd = m - h - q
                sc = sd + m
                assert sd == -r - (h + 1 - f)
                assert sc < 0
                if m <= h + 1 - f:
                    assert m == h + 1 and not f and sc == -r and sc + 1 < 0
            q = m - h - len(ranks)
            degree = 17 - 2 * r + h - 2 * m + 3 * q
            sign = (-1) ** (r - m)
            symmetric_degree = degree - 3 * int(sign == -1)
            count = sum(
                (symmetric_degree - 3 * j) % 2 == 0
                for j in range(symmetric_degree // 3 + 1)
            )
            print(r, h, m, q, degree, sign, count)
            if r == 2:
                assert degree < 6 * m
            else:
                assert not count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    brackets()
    rows()
