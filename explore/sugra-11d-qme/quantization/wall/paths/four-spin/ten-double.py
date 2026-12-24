"""Two-radical marks at determinant ten. Run with Python 3.11+ and assertions."""

import importlib.util
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

assert __debug__
w = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "secondary", w.parent / "spin-ten" / "secondary.py"
)
sec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sec)
R = sec.rect


# 0,1 are the two heads, 2,3 the tails, 4,5 the radical.
# The extra label 6 is odd and only makes the passive cochain even.
def isodd(p):
    return p in (2, 3, 6)


sec.isodd = isodd
ep, unpack = sec.ep, sec.unpack
sec.odd = [(k + sec.isodd(i) + sec.isodd(j)) % 2 for k, i, j in map(unpack, range(384))]
R.odd = sec.odd


@cache
def mark(k, n, r, t):
    """Length, head count and the two radical counts. (0,0,0,2) denotes a passive cochain."""
    if k == 0 and t == 2:
        return tuple(ep(0, i, 6)[0] for i in (2, 3))
    return tuple(
        ep(k, i, j)[0]
        for i in range(6)
        for j in range(i, 6)
        if (i < 2) + (j < 2) == n
        and (i == 4) + (j == 4) == r
        and (i == 5) + (j == 5) == t
        and ep(k, i, j)[1]
    )


def kind(h):
    k, i, j = unpack(h)
    if j == 6:
        return (0, 0, 0, 2)
    return k, (i < 2) + (j < 2), (i == 4) + (j == 4), (i == 5) + (j == 5)


@cache
def convert(h, i):
    k, p, q = unpack(h)
    if k >= 5 or q == 6:
        return ()
    out = []
    for j, t in enumerate((p, q)):
        if t not in (2, 3):
            continue
        for r in range(2):
            c = R.S[i][r][t - 2] * (-1 if j and not sec.isodd(p) else 1)
            a, z = ep(k + 1, p if j else r, r if j else q)
            if c * z:
                out.append((a, c * z))
    return tuple(out)


sec.mark = mark
sec.kind = kind
sec.convert = R.convert = convert
sec.M = tuple(
    (k, n, r, t)
    for k in range(1, 6)
    for n in range(3)
    for r in range(3 - n)
    for t in range(3 - n - r)
    if k > n and not (k == 1 and r + t == 2) and mark(k, n, r, t)
)
real_seg = sec.su_segment


@cache
def mass(v, t):
    if v[:2] == (1, 1) and sum(v[2:]) == 1:
        return Counter(
            (tuple((i in a) + (i in b) for i in range(5)), 2 * d - t)
            for d in range(max(t - 5, 0), min(t, 5) + 1)
            for a in combinations(range(5), d)
            for b in combinations(range(5), t - d)
        )
    return real_seg(v, t)


sec.su_segment = mass


@cache
def shorter_high(b, words, mu, gaps):
    """Pack repeated odd singleton labels into one exterior column before enumerating."""
    assert b == 0
    us = [
        tuple(combinations_with_replacement(mark(*v), t))
        for v, t in sorted(Counter(words).items())
    ]
    out = []
    for h0 in product(*us):
        labels = tuple(sorted(sum(h0, ())))
        blocks = []
        for label, n in sorted(Counter(labels).items()):
            m = label // 64
            if sec.odd[label] and m <= 1:
                if n > (5 if m == 1 else 1):
                    break
                blocks.append((label, m * n, n))
            else:
                blocks.extend([(label, m, 1)] * n)
        else:
            lens = tuple(length for _, length, _ in blocks)
            B = []
            for masks in R.place(lens, mu):
                walk = []
                for (h, _, n), mask in zip(blocks, masks, strict=True):
                    if n == 1:
                        walk.append((h << 5) + mask)
                    else:
                        walk.extend(
                            (h << 5) + (1 << e) for e in range(5) if mask >> e & 1
                        )
                if walk != sorted(walk) or any(
                    walk[j] == walk[j + 1] and sec.odd[walk[j] >> 5]
                    for j in range(len(walk) - 1)
                ):
                    continue
                B.append(tuple(walk))
            t = sum(sec.weight[h] for h in labels)
            assert t % 2 == 0
            for j, X in R.nullspace(R.highcols(B, gaps)):
                out.append((B[j], {B[i]: u for i, u in X.items()}, t // 2))
    return out


R.highest = sec.highest = shorter_high
pairs = run_path(str(w / "pairs.py"))
rho = {
    0: [(10,) * 5],
    1: [(11, 10, 10, 10, 8)],
    2: [
        tuple(12 - x for x in reversed(v))
        for v in pairs["highest"](
            pairs["alternating_square"](pairs["quadratic_weights"]())
        )
    ],
}


@cache
def tau_list(h, n, axes, mu, L):
    N = 10 + h
    targets = [tuple(N - x for x in reversed(v)) for v in rho[h]]
    after = tuple({u for v in targets for u in sec.pieri(v, (1,) * n)})
    return tuple(
        sorted(
            t
            for t in (
                tuple(N - x for x in reversed(y))
                for y in sec.pieri(tuple(N - x for x in reversed(mu)), L)
            )
            if min(t) >= 0
            and any(
                all(x >= y for x, y in zip(t, a))
                and all(x >= y for x, y in zip(a, t[axes + 1 :]))
                for a in after
            )
        )
    )


def things(h, q, p, n, axes):
    N = 10 + h
    ell = 17
    for j in range(2):
        beta = q - 18 - j
        if beta < n:
            continue
        T = 2 * p + 4 + j - 2 * n
        if T < 0:
            continue
        for H in range(beta - n + 1):
            for ws in sec.marks(beta - n - H):
                for k1, k2 in product(range(3), repeat=2):
                    y1 = (T + 1) // 2 - k1 - sum(x[2] for x in ws)
                    y2 = T // 2 - k2 - sum(x[3] for x in ws)
                    if min(y1, y2) < 0 or max(y1, y2) > 10:
                        continue
                    wds = tuple(
                        sorted(
                            ws
                            + ((1, 1, 1, 0),) * y1
                            + ((1, 1, 0, 1),) * y2
                            + ((0, 0, 1, 0),) * k1
                            + ((0, 0, 0, 1),) * k2
                            + ((0, 0, 0, 2),) * j
                        )
                    )
                    cols = tuple(sorted(tuple(x[0] for x in ws) + (1,) * (y1 + y2)))
                    d = q - 16 - j - p + k1 + k2 - sum(x[0] - 1 for x in ws)
                    for z, ix, g, a in sec.paired(N, H, d):
                        mu = tuple(N - x for x in reversed(a))
                        ax = tuple(x - 3 for x in a)
                        num = 5 - axes - 1
                        if num > 0 and sum(a[:num]) + sum(
                            min(x[0], num) for x in ws
                        ) + min(y1, 2 * num) + min(y2, 2 * num) + n < min(
                            sum(r[-num:]) for r in rho[h]
                        ):
                            continue
                        for tau in tau_list(h, n, axes, mu, cols):
                            V = sec.mult(wds, mu, tau)
                            L = R.spin(g)
                            val = sum(V[i] * L[i] for i in V)
                            if val:
                                yield tau, (ell, 0, wds, H, d, ax, z, ix, g, V, L, val)


def rank(h, p, n, axes):
    N = 10 + h
    groups = defaultdict(lambda: [[], []])
    for j, q in enumerate((19 - h, 20 - h)):
        for tau, x in things(h, q, p, n, axes):
            cost = tuple(sorted((a - b, r, t) for a, b, r, t in x[2]))
            groups[tau, x[6], cost][j].append(x)
    counts = Counter()
    for (tau, z, cost), (L, T) in sorted(groups.items()):
        if not T:
            continue
        counts["terms"] += 1
        counts["middle"] += sum(x[-1] for x in T)
        V = [(x, pivot, v) for x in T for pivot, v in R.invariants(x, N, tau)]
        A = []
        for x in L:
            for pivot, v in R.invariants(x, N, tau):
                full = sec.cycle(x, N, v)
                coord = {}
                restored = defaultdict(dict)
                for i, (x1, p1, v1) in enumerate(V):
                    a = full.get((x1[2], x1[7]), {}).get(p1, 0)
                    if a:
                        coord[i] = a
                        R.axpy(restored[(x1[2], x1[7])], v1, a)
                assert dict(full) == dict(restored), (x, tau, full, restored)
                A.append(coord)
        B = [R.image(x, N, v) for x, pivot, v in V]
        for a in A:
            b = {}
            for i, t in a.items():
                R.axpy(b, B[i], t)
            assert not b
        inc = len(A) - len(list(R.nullspace(A)))
        ker = len(list(R.nullspace(B)))
        counts["incoming"] += inc
        counts["outgoing"] += len(B) - ker
        counts["gap"] += ker - inc

        assert ker == inc, (h, p, n, tau, z, cost, inc, len(B), len(B) - ker)
    if counts:
        print(
            "rank",
            h,
            p,
            n,
            counts["terms"],
            counts["incoming"],
            counts["middle"],
            counts["outgoing"],
        )
    return counts


@cache
def widths(size, axes):
    return tuple(
        c for c in combinations_with_replacement(range(6), axes) if sum(c) == size
    )


@cache
def reaches(h, strip, before):
    return any(
        all(i <= j for i, j in zip(before, v))
        and all(i >= j for i, j in zip(before, v[strip:]))
        for v in rho[h]
    )


def boundaries(h):
    # Additional determinant characters, two passive cochains, old currents,
    # and the top two values of p. Every colour power is allowed.
    q = 20 - h
    kept = set()
    for ell, s, j in product((17, 18), (0, 1), range(3)):
        beta = q - 18 - 2 * (ell - 17) - 2 * s - j
        for n in range(beta + 1):
            for p in range(n - (4 + j) // 2, 9):
                if p <= 6 and ell == 17 and not s and j <= 1:
                    continue
                for axes in (1,) if p <= 6 else (2, 3) if p == 7 else (3,):
                    free = n - int(p == 7 and axes == 3)
                    if free < 0:
                        continue
                    T = 2 * p + 4 + j - 2 * n
                    for H in range(beta - n + 1):
                        for ws in sec.marks(beta - n - H):
                            for k in range(min(T, 4) + 1):
                                y = T - k - sum(v[2] + v[3] for v in ws)
                                if y < 0:
                                    continue
                                d = (
                                    q
                                    - ell
                                    + 1
                                    - j
                                    - p
                                    + k
                                    - 2 * s
                                    - sum(v[0] - 1 for v in ws)
                                )
                                for z, ix, g, a in sec.paired(10 + h, H, d):
                                    for c, b in product(
                                        widths(y, 4), widths(free, axes)
                                    ):
                                        cols = tuple(
                                            sorted(
                                                t
                                                for t in c
                                                + b
                                                + (s,)
                                                + tuple(x[0] for x in ws)
                                                if t
                                            )
                                        )
                                        if any(
                                            reaches(h, axes + s + 1, v)
                                            for v in sec.pieri(a, cols)
                                        ):
                                            kept.add(
                                                (ell, j, s, p, n, k, H, y, ws, z, a)
                                            )
    if h:
        assert not kept
    else:
        assert kept == {
            (ell, j, 0, p, 0, 4, 0, 0, (), (7,) * 4, (10,) * 5)
            for ell, j, p in ((18, 0, 0), (17, 2, -1))
        }
    print("other rows", h, len(kept), sorted(kept))


if __name__ == "__main__":
    print("h p n blocks incoming middle outgoing")
    for h in (2, 1, 0):
        boundaries(h)
        count = Counter()
        for p in range(-2, 7):
            for n in range(3 - h):
                count.update(rank(h, p, n, 1))
        print(
            "total",
            h,
            count["terms"],
            count["incoming"],
            count["middle"],
            count["outgoing"],
        )
