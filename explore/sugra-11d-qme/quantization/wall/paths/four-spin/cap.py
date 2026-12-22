"""One leading column of the three-head resolution."""

from functools import cache
from itertools import combinations_with_replacement, product


@cache
def words(e, i=0):
    if e == 0:
        return {((0,) * 4, ())}
    if e < 0:
        return set()
    out = set()
    for l, (k, r, s) in enumerate(types[i:], i):
        if k - 1 > e:
            break
        for n, w in words(e + 1 - k, l):
            out.add((tuple(x + (j == r) + (j == s) for j, x in enumerate(n)), (k,) + w))
    return out


@cache
def kol(d, y, a):
    # Remove row y+1 and restore the exterior top of X12.
    out = []
    for z in combinations_with_replacement(range(d + a + 1), 3):
        if sum(z) != d + a:
            continue
        lam = tuple(x for t in reversed(z) for x in (t, t))
        if lam[y] != a:
            continue
        out.append(tuple(x + (j < y) for j, x in enumerate(lam) if j != y))
    return out


@cache
def sing(A, h2, h3, t):
    # X11,12,13,22,23,33 then B1,B2,B3
    if min(A, h2, h3, t) < 0:
        return []
    out = []
    for x in range(6):
        for y in range(6):
            for z in range(6):
                a = A - 2 * x - y - z
                if a < 0 or a > t:
                    continue
                l, r = h2 - y, h3 - z
                if min(l, r) < 0:
                    continue
                for z23 in range(min(l, r, 5) + 1):
                    for z22 in range(min(5, (l - z23) // 2) + 1):
                        b = l - z23 - 2 * z22
                        c = t - a - b
                        if (
                            not 0 <= c <= r - z23
                            or (r - z23 - c) % 2
                            or r - z23 - c > 10
                        ):
                            continue
                        out.append((x, y, z, z22, z23, (r - z23 - c) // 2, a, b, c))
    return out


def test(Q):
    # Resolution homology uses Q = letters - (2+t) - p2-p3-k + j.
    for p0 in range(9):
        for b in range(p0 + 1):
            u, v = p0 + b, p0 - b
            if b + Q < 16 or 10 + min(5, 17 - u) + min(5, v + 1) + b + Q - 16 < 18:
                continue
            for j in range(1 + Q - 6 - b):
                for j2, k, p2, p3 in product(
                    range(j + 1), range(1 + Q - 6 - b - j), (0, 1), (0, 1)
                ):
                    j3 = j - j2
                    E2, E3 = 17 - u + j2 - p2, v + 1 + j3 - p3
                    if 18 > 10 + min(5, E2) + min(5, E3) + Q - 16 + b - k - 2 * j:
                        continue
                    e = Q - 16 + b + p2 + p3 + k - j
                    for d in range(e + 1):
                        for (i1, i2, i3, it), w in sorted(words(e - d)):
                            for t in range(j + k + it, 46 - Q - 2 - p2 - p3 - k + j):
                                for x, y, z, l, m, n, a, bb, c in sing(
                                    18 + t + p2 + p3 + k - i1 - d,
                                    E2 - i2 - d,
                                    E3 - i3,
                                    t - j - k - it,
                                ):
                                    ss = (x, z, l, m, n) + w
                                    for lam in kol(d, y, a):
                                        cap = (
                                            sum(lam[:2])
                                            + sum(min(2, g) for g in ss)
                                            + bb
                                            + c
                                        )
                                        if lam[0] > 9 or max(bb, c) > 9:
                                            continue
                                        second = (
                                            lam[1] + sum(i > 0 for i in ss) + bb + c
                                        )
                                        yield (u, v), cap, second


types = [
    (k, i, j)
    for k in range(2, 6)
    for i in range(4)
    for j in range(i, 4)
    if i != j or k % 2 == (i < 3)
    if (k, i, j) != (2, 0, 1)
]
if __name__ == "__main__":
    assert __debug__
    for q in range(0, 15, 2):
        out = list(test(q))
        print("degree", q, "profiles", len(out))
        if not out:
            continue
        print("bound at two rows", max(x for _, x, _ in out))
        if q <= 12:
            assert all(x <= q for _, x, _ in out)
        else:
            print(
                "second row when first two total at least 14",
                max((y for _, x, y in out if x >= 14), default="empty"),
            )
            assert all(x < q or y < 7 for _, x, y in out)
