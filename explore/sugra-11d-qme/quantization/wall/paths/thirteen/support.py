"""Pfaffian creation, rectangular cohomology and transport at determinant 13."""

import sys
from collections import defaultdict
from functools import cache
from itertools import pairwise
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [
    str(here),
    str(here.parent / "twelve"),
    str(here.parent / "eleven-scalar"),
]
import check
import hooks
import prepare
import transport

import shape

assert prepare.paths == (here.parent / "twelve").resolve().parent


def dual(w):
    return tuple(13 - i for i in reversed(w))


def profiles():
    H = transport.rows()
    H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})
    for h in range(6):
        for four in range((12 - h) // 4 + 1):
            for two in range((12 - h - 4 * four) // 2 + 1):
                q = 31 - h - 2 * two - 4 * four
                W = {dual(w) for i in (0, 3, 5) if i <= h for w in H[h - i]}
                if h == 0 and two and not four:
                    W = {dual((two - i, two - i, i, i, 0)) for i in range(two // 2 + 1)}
                else:
                    # Remove the potential column first. Deduplicate before
                    # removing the nonempty horizontal strip.
                    columns = (2,) * two + (4,) * four
                    floor = 3 if q <= 20 else int(q == 21)
                    width = 13 if two and not four and h in (1, 2) else 0
                    for i, j in enumerate(columns):
                        T = {v for w in W for v in hooks.shrink(w, j - 1)}
                        size = q + sum(columns[i + 1 :])
                        W = {
                            v
                            for u in T
                            for v in hooks.horizontalstrip.__wrapped__(u)
                            if v != u
                            and v[4] >= floor
                            and v[0] >= width
                            and sum(v) >= size
                        }
                        hooks.shrink.cache_clear()
                if h == 0 and four == 1 and not two:
                    W &= {dual((1, 1, 1, 1, 0))}
                if q <= 27:
                    W &= hooks.support(q, 13 + h)
                W = {w for w in W if sum(w) >= q and min(w) >= 0}
                if q <= 20:
                    W = {w for w in W if w[0] <= 5 and w[4] >= 3}
                if q == 21:
                    W = {w for w in W if w[0] <= 7 and w[4] >= 1}
                if two and not four and h in (1, 2):
                    W = {w for w in W if w[0] >= 13}
                yield (h, q, two, four), W
                for f in (hooks.shifted, hooks.vert):
                    f.cache_clear()


@cache
def marks(size, small=3):
    return ((),) + tuple(
        (t,) + v for t in range(small, min(size + 2, 7)) for v in marks(size - t + 1, t)
    )


@cache
def possible(w, m, j, b, size, tail, spatial):
    # Upper bounds on the five selected rows from the spectator and j kernels.
    n = w[0]
    ub = tuple(min(w[i] - 3, w[i - 1] - 3 - j if i else n - 3) for i in range(5))
    selected = sum(w) - 15 - spatial + m
    if selected < 0 or selected > size:
        return False
    for I in check.sh(m):
        hi = [size] * 8
        for i, row in enumerate(I):
            hi[row] = ub[i] + row - i
        if I[0] == 1:
            hi[0] = hi[1] + b
        for i in range(1, 8):
            hi[i] = min(hi[i], hi[i - 1])
        if min(hi) < 0 or sum(hi) < size or hi[0] + hi[1] + tail < size:
            continue
        if sum(hi[i] for i in I) < selected:
            continue
        if sum(hi[i] for i in range(8) if i not in I) < size - selected:
            continue
        if sum(hi[i] for i in I if i < 2) + tail < selected:
            continue
        if sum(hi[i] for i in range(2) if i not in I) + tail < size - selected:
            continue
        return True
    return False


def rectangular(n, tau, m, V, cols, size, tail, b):
    for sigma in shape.full(tau, V):
        alpha = tuple(n - 3 - x for x in reversed(sigma))
        for I in check.sh(m):
            beta = tuple(x + y - i for i, (x, y) in enumerate(zip(alpha, I)))
            if min(beta) < 0 or any(x < y for x, y in pairwise(beta)):
                continue
            g = size - sum(beta)
            if g < 0:
                continue
            J = tuple(j for j in range(8) if j not in I)
            lo = tuple(next((beta[i] for i, r in enumerate(I) if r > j), 0) for j in J)
            hi = tuple(
                next((beta[i] for i, r in reversed(list(enumerate(I))) if r < j), g)
                for j in J
            )
            if not sum(lo) <= g <= sum(hi):
                continue
            for x in range(lo[0], min(hi[0], g) + 1):
                for y in range(lo[1], min(hi[1], x, g - x) + 1):
                    z = g - x - y
                    if not lo[2] <= z <= min(hi[2], y):
                        continue
                    F = [0] * 8
                    for p, t in zip(I, beta):
                        F[p] = t
                    for p, t in zip(J, (x, y, z)):
                        F[p] = t
                    assert (
                        min(F) >= 0
                        and sum(F) == size
                        and all(s >= t for s, t in pairwise(F))
                    )
                    if sum(F[2:]) > tail:
                        continue
                    if any(s - t > b for s, t in zip(F[::2], F[1::2])):
                        continue
                    if sum(F[::2]) - sum(F[1::2]) > cols:
                        continue
                    gamma = tuple(
                        t + 5 + i - j for i, (t, j) in enumerate(zip((x, y, z), J))
                    )
                    if check.spin(gamma)[0]:
                        yield tuple(F), sigma, I, gamma


def sectors(q, w):
    n = w[0]
    tau = tuple(n - y for y in reversed(w))
    for ell in range(17, (q + 15) // 2 + 1):
        u = q + 15 - 2 * ell
        for T in marks(u):
            for v, M, shift in shape.parts(T):
                L = sum(d * a for d, a, t in M)
                vsize = sum(d * a for d, a, t in v)
                K = sum(a for d, a, t in M)
                remain = u - sum(x - 1 for x in T) + shift
                for k in range(remain + 1):
                    for r in range(min(10, remain - k) + 1):
                        m = remain - k - r
                        if m > 15:
                            continue
                        A = sum(w) - ell - 2 * r - 2 * k - sum(T)
                        b = k + K
                        tail = 8 * k + L
                        ov = ((2, r, 1),) if r else ()
                        for j in range(min(n, A // 2) + 1):
                            size = 2 * (A - 2 * j) + 4 * k + L
                            if m < 5 and (
                                size > 8 * (n - 3) or size - tail > 2 * (n - 3)
                            ):
                                continue
                            if m < 10 and size - tail > 2 * (n - 2) + b:
                                continue
                            if m < 5 and size > 2 * max(0, n - 3) + 6 * max(
                                0, n - 3 - j + m // 4
                            ):
                                continue
                            if not possible(
                                w, m, j, b, size, tail, vsize + 4 * j + 2 * r
                            ):
                                continue
                            V = tuple(sorted(ov + v + (((4, j, 0),) if j else ())))
                            for R in rectangular(
                                n, tau, m, V, 4 * k + L, size, tail, b
                            ):
                                yield ell, T, k, r, j, m, v, M, shift, R


def main():
    tests = defaultdict(set)
    positions = {}
    for (h, q, two, four), W in profiles():
        tests[q].update(W)
        positions[h, q, two, four] = W
    keep = defaultdict(set)
    for q in sorted(tests):
        for w in sorted(tests[q]):
            rows = list(sectors(q, w))
            if rows:
                keep[q].add(w)
                print("rows", q, w, len(rows))
            shape.reset()
            possible.cache_clear()
        print("types", q, len(tests[q]), len(keep[q]))
    out = {}
    for t, W in positions.items():
        h, q, two, four = t
        V = sorted(W & keep[q])
        if V:
            out[t] = V
        print("position", h, q, two, four, len(W), len(V))
    print("total", len(positions), sum(map(len, tests.values())))
    for t, V in out.items():
        print("remaining", *t, V)
    A = (4, 4, 4, 4, 3)
    B = (5, 5, 3, 3, 3)
    assert out == {
        (0, 19, 4, 1): [A, B],
        (2, 19, 3, 1): [B],
        (3, 20, 4, 0): [(5, 4, 4, 4, 4), (5, 5, 4, 4, 3), (5, 5, 4, 4, 4)],
        (4, 19, 4, 0): [A, B],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
