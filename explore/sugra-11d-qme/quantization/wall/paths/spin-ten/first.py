"""First Clifford family. Multiplicity-free upper bounds for the spatial support."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement

# 0 is the odd endpoint, 1 and 2 are even.
words = [
    (k, i, j)
    for k in range(2, 6)
    for i in range(3)
    for j in range(i, 3)
    if i != j or (k % 2 == 1) == (i > 0)
]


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


def fits(w, h, s, r):
    # One extra single box per two-current, one exterior triple per four-current or vector.
    N = 10 + h
    n = h + s + r
    return any(
        x[0] <= N and (n >= 5 or x[4 - n] == N)
        for x in pieri(w, (1,) * s + (3,) * (h + r))
    )


@cache
def marks(e, start=0):
    if e == 0:
        return {((), 0, 0)}
    out = set()
    for index, (k, i, j) in enumerate(words[start:], start):
        if (k, i, j) == (2, 1, 2) or k > e + 1:
            continue
        for ks, i1, i2 in marks(e + 1 - k, index):
            out.add(((k,) + ks, i1 + (i == 1) + (j == 1), i2 + (i == 2) + (j == 2)))
    return out


@cache
def kostant(N, holes, d0, L):
    if not 0 <= holes <= 10 or L < 0:
        return set()
    out = set()
    for chosen in combinations(range(7), 5):
        if sum(chosen) - 10 != holes:
            continue
        J = tuple(x for x in range(7) if x not in chosen)
        for lo, mid, hi in combinations_with_replacement(range(N + 1), 3):
            z = (hi, hi, mid, mid, lo, lo, 0)
            if sum(z[i] for i in chosen) - hi - mid - lo != d0:
                continue
            b = tuple(z[i] + 5 + j - i for j, i in enumerate(J))
            if not b[1] <= L <= b[0]:
                continue
            a = tuple(z[i] + j - i + 2 for j, i in enumerate(chosen))
            if a[0] <= N:
                out.add((a, sum(b)))
    return out


def supports(f, h):
    N = 10 + h
    groups = {}
    for p in range(2):
        for j in range(6):
            for s in range(6):
                for r in range(3):
                    e0 = 6 + f - h - 2 * s - 4 * r - j + p
                    budget = e0 + f - j - 7
                    if budget < 0:
                        continue
                    for e in range(2 * budget + 1):
                        for ks, i1, i2 in marks(e):
                            holes = budget - e - len(ks) + i1 + i2
                            if holes < 0:
                                continue
                            L = 5 - f - p - len(ks) + i1
                            for alpha, b in kostant(N, holes, e0 - e, L):
                                # Required ordinary lowering weight.
                                delta = 2 * L - b + i2 - i1
                                if (p == 1 and delta < 0) or (p == 0 and delta > 0):
                                    continue
                                for w in pieri(alpha, ks):
                                    if fits(w, h, s, r):
                                        groups.setdefault((s, r), set()).add(w)
    return groups


def transport(h, s, r, w):
    t = h + s + r
    if t <= 5 and w[5 - t] + s + r + 2 < 10:
        return "width"
    if t <= 5 and w[5 - t] + s + r + 2 == 10:
        if h == 1:
            assert s == 4 and r == 0
            return "one active current row"
        assert r == 0 and (s or h >= 3)
        return "five rows"
    if t == 5:
        assert h == 5 and r == s == 0 and w[1] <= 7
        return "six rows, passive strip"
    if t == 6:
        assert w[0] + s + r <= 7 and (s or r) and h >= 3
        return "six rows"
    assert t == 7 and h == 5 and s == 2 and r == 0
    assert w in ((4, 4, 2, 2, 2), (3, 3, 3, 3, 2), (3, 3, 3, 3, 3))
    return "seven rows"


def main():
    for f in (1, 3, 5):
        for h in range(6):
            for (s, r), ws in sorted(supports(f, h).items()):
                assert h > 0
                tests = Counter(transport(h, s, r, w) for w in ws)
                print(
                    "f",
                    f,
                    "h",
                    h,
                    "currents",
                    s,
                    r,
                    "types",
                    len(ws),
                    sorted(tests.items()),
                )
                if h == 2:
                    # Two quadratics, at most one potential column per current.
                    assert (
                        max(
                            sum(w[: 5 - s - r]) + 4 + s + 3 * r - 10 * (5 - s - r)
                            for w in ws
                        )
                        < 0
                    )


if __name__ == "__main__":
    assert __debug__
    main()
