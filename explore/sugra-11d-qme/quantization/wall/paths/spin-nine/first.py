"""First family of the two-spinor kernel in total degree 23."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement

# Label zero denotes the odd endpoint. The other two labels are even.
words = [
    (k, i, j)
    for k in range(2, 6)
    for i in range(3)
    for j in range(i, 3)
    if i != j or (k % 2 == 1) == (i > 0)
]


@cache
def paths(e, start=0):
    if e == 0:
        return [()]
    return [
        ((k, i, j),) + tail
        for index, (k, i, j) in enumerate(words[start:], start)
        if k - 1 <= e
        for tail in paths(e - k + 1, index)
    ]


def counts(word):
    return tuple(sum((i == u) + (j == u) for _, i, j in word) for u in range(3))


def allowed(N, cols, known, strips):
    """Necessary Pieri inequalities on deleting any collection of strips."""
    unknown = 5 * N - sum(cols) - sum(known)
    if max(known, default=0) > N or unknown < 0 or unknown > strips * N:
        return False
    for z in range(strips + 1):
        for drop in range(len(known) + 1):
            rows = 5 - strips + z - drop
            if rows <= 0:
                continue
            bound = (
                sum(min(rows, k) for k in cols)
                + sum(sorted(known, reverse=True)[drop:])
                + min(unknown, z * N)
            )
            if bound < rows * N:
                return False
    return True


def branch(m, h):
    for s in range((4 + m - h) // 2 + 1):
        for r in range((4 + m - h - 2 * s) // 4 + 1):
            for word in paths(4 + m - h - 2 * s - 4 * r):
                yield (
                    s,
                    r,
                    word,
                    counts(word),
                    [k for k, _, _ in word] + [2] * s + [4] * (r + h),
                )


def small(m, h):
    """Check m=0 in full and m=1 at t <= 1 before the odd reflection."""
    N = 9 + h
    for s, r, W, (tau, i1, i2), cols in branch(m, h):
        n = (34 - 2 * m + tau - i1 - i2) // 2
        for a in range(6):
            for b in range(6):
                c = n - a - b
                if not 0 <= c <= 5:
                    continue
                v = 17 - 2 * m - i2 - b - 2 * c
                if v < 0:
                    continue
                for u in range(N + 1):
                    t = u + v + tau
                    if m and t > 1:
                        continue
                    assert i1 + 2 * a + b + u == 17 + t
                    if allowed(N, cols + [a, b, c], [u, v], 1 + s + r + h):
                        yield (s, r, W, t)


def reflected(m, h, j):
    """Cochain degree j=0,1 after removing the spinor momentum and X22."""
    N = 9 + h
    for s, r, W, (tau, i1, i2), cols in branch(m, h):
        n = (32 - 2 * (m - j) + tau - i1 - i2) // 2
        for a in range(max(n - 5, 0), min(n, 5) + 1):
            b = n - a
            v = 16 - 2 * (m - j) - i2 - b
            if v < 0:
                continue
            for u in range(N + 1):
                t = u + v + tau - 1
                if t < 0 or (j and 2 * m - 1 + t > n):
                    continue
                assert i1 + 2 * a + b + u == 17 + t
                if allowed(N, cols + [a, b], [u, v], s + r + h):
                    yield s, r, W, (a, b, u, v), t


def separate(m, h):
    """Only X11, B2 and odd longer words with both labels 1."""
    t = 15 - 2 * m
    if t < 0 or 4 + m - h < 7 + t:
        return
    for l in range(1, 10 + h):
        if (m - l) % 2 == 0 or m - l > 5:
            continue
        for s, r, W, (tau, i1, i2), cols in branch(m, h):
            a = (17 + t - i1) // 2
            if tau or i2 or not 0 <= a <= 5:
                continue
            if allowed(9 + h, cols + [a], [t + 1 + l], s + r + h):
                yield (s, r, W, l)


def high_grades():
    for m in (9, 10):
        for h in range(22 + 10 - 3 * m):
            q = 21 - h
            for c in range(2):
                for x in range(6):
                    b = m - c - x
                    q0 = x + 3 * b + 5 * c
                    for r in range((q - q0) // 4 + 1):
                        s = (q - q0 - 4 * r) // 2
                        if 2 * s + 4 * r + q0 != q:
                            continue
                        # First test all inputs, then one Taylor order <= 2.
                        cols = (x > 0) + b + c + r + s
                        strips = 1 + r + s + h
                        if cols >= 9 or strips >= 5:
                            assert h > 0 and cols + 2 < 9 and strips == 5
                            print(
                                "high grade, polynomial insertion", m, h, x, b, c, s, r
                            )


def positive():
    for h in range(13):
        for m in (0, 1):
            assert not list(small(m, h))
        for m in range(1, 9):
            assert not list(separate(m, h))
        for m in (2, 4, 6):
            for item in reflected(m, h, 1):
                assert m == 4
                print("degree one", h, item)
        for m in (1, 3):
            for s, r, W, (a, b, u, v), t in reflected(m, h, 0):
                assert (m, h, s, r, W, a, b, v) == (
                    3,
                    4,
                    0,
                    0,
                    ((2, 1, 2),) * 3,
                    5,
                    5,
                    2,
                )
                assert t == u + 1
    print("small orders and separate cohomologies verified")


@cache
def pieri(shape, cols):
    if not cols:
        return {shape}
    out = set()
    for ix in combinations(range(5), cols[0]):
        beta = tuple(n + (i in ix) for i, n in enumerate(shape))
        if beta == tuple(sorted(beta, reverse=True)):
            out.update(pieri(beta, cols[1:]))
    return out


def higher(Y, first=True):
    if not Y:
        yield ()
        return
    k = Y[0]
    for n, i, j in words:
        if n != k or (first and k % 2 and (i, j) != (1, 1)):
            continue
        for tail in higher(Y[1:], first and k % 2 == 0):
            yield ((k, i, j),) + tail


def room(shape, N, v, strips):
    if shape[0] > N or sum(shape) + v > 5 * N or v > N - shape[-1]:
        return False
    if strips >= 5:
        return True
    if strips < 4 and shape[3 - strips] != N:
        return False
    return shape[4 - strips] >= N - v


def profiles(h):
    N = 9 + h
    choices = {
        (s, r, tuple(k for k, _, _ in W if k >= 3))
        for s, r, W, _, _ in reflected(5, h, 0)
    }
    print("long profiles", h, len(choices))
    for s, r, Y in sorted(choices):
        assert sum(k % 2 for k in Y) <= 2
        q = 9 - h - 2 * s - 4 * r - sum(k - 1 for k in Y)
        for j in range(q + 1):
            for Z in higher(Y):
                for n in range(q + 1 - j):
                    for U in combinations_with_replacement(
                        ((2, 0, 0), (2, 0, 1), (2, 0, 2)), n
                    ):
                        d = q - j - n
                        W = U + Z
                        _, i1, i2 = counts(W)
                        for v in range(1 + i1 - len(W)):
                            a = 5 + v + len(W) - i1
                            b = 7 + j - v - i2 - d
                            if not 0 <= a <= 5 or not 0 <= b <= 5:
                                continue
                            for low, mid, top in combinations_with_replacement(
                                range(N + 2), 3
                            ):
                                L = (top, top, mid, mid, low, low)
                                u = L[b]
                                if top + mid + low - u != d:
                                    continue
                                alpha = tuple(
                                    x + 1 - (i > b) for i, x in enumerate(L) if i != b
                                )
                                cols = tuple(
                                    sorted(
                                        [k for k, _, _ in W]
                                        + [a]
                                        + [2] * s
                                        + [4] * (r + h)
                                    )
                                )
                                strips = h + s + r
                                if any(
                                    room(beta, N, v, strips)
                                    for beta in pieri(alpha, cols)
                                ):
                                    yield s, r, j, W, d, a, b, u, v, alpha


def main():
    high_grades()
    positive()
    results = Counter()
    for h in range(13):
        shapes = set()
        for s, r, j, W, d, a, b, u, v, alpha in profiles(h):
            assert r == 0
            results[h, s] += 1
            for y in pieri(alpha, (a,) + tuple(k for k, _, _ in W) + (1,) * v):
                shapes.add((s, y))
            if h == 7 or (h == 5 and s == 1) or h == 3:
                assert d == 2 and not W and a == b == 5 and v == 0
                print("bottom", h, s, j, d, u, alpha)
        for s in sorted({s for s, _ in shapes}):
            group = sorted(x for s0, x in shapes if s0 == s)
            width = max(x[0] for x in group)
            last = min(x[4] for x in group)
            print(
                "transport",
                h,
                s,
                "profiles",
                results[h, s],
                "types",
                len(group),
                "max",
                width,
                "min",
                last,
            )
            if h + s <= 5:
                assert s + width + 2 < 9
            elif h == 6:
                assert width <= 5 and last >= 1
            else:
                assert (h, s) in ((5, 1), (7, 0))
    assert results == {
        (3, 2): 3,
        (4, 1): 7,
        (5, 0): 30,
        (5, 1): 3,
        (6, 0): 7,
        (7, 0): 3,
    }


if __name__ == "__main__":
    assert __debug__
    main()
