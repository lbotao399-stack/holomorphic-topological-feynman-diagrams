"""Two-spinor second family at order ten. Run under Python 3.10+ with -IB."""

import importlib.util
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from runpy import run_path

# Reuse the rectangular Pieri operators in a private copy with the enlarged marks.
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "rectangular", HERE.parent / "eleven-scalar" / "check.py"
)
rect = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rect)
pieri = run_path(str(HERE / "first.py"))["pieri"]
EMPTY = rect.EMPTY


def isodd(p):
    return p in (2, 3, 5)


def ep(k, p, q):
    if p <= q:
        if p == q and k % 2 == isodd(p):
            return 0, 0
        return 64 * k + 8 * p + q, 1
    return 64 * k + 8 * q + p, (-1) ** (k + 1 + (isodd(p) and isodd(q)))


def unpack(h):
    return h // 64, h // 8 % 8, h % 8


colour = [1, -1, -1, 1, 0, 0, 0, 0]
odd = [(k + isodd(p) + isodd(q)) % 2 for k, p, q in map(unpack, range(384))]
weight = [colour[p] + colour[q] for k, p, q in map(unpack, range(384))]


# (k, #U, #Z) or (0,0,2) for the passive Sym^j W factor
def mark(k, n, z):
    if k == 0 and z == 2:
        return (ep(k, 2, 5)[0], ep(k, 3, 5)[0])
    return tuple(
        ep(k, p, q)[0]
        for p in range(5)
        for q in range(p, 5)
        if (p < 2) + (q < 2) == n and (p == 4) + (q == 4) == z and ep(k, p, q)[1]
    )


def kind(h):
    k, p, q = unpack(h)
    if q == 5:
        return (0, 0, 2)
    return k, (p < 2) + (q < 2), (p == 4) + (q == 4)


M = tuple(
    (k, n, z)
    for k in range(1, 6)
    for n in range(3)
    for z in range(3 - n)
    if k > n and (k, n, z) != (1, 0, 2) and mark(k, n, z)
)


@cache
def marks(b, start=0):
    if b == 0:
        return ((),)
    return tuple(
        (v,) + tail
        for i, v in enumerate(M[start:], start)
        if v[0] - v[1] <= b
        for tail in marks(b - v[0] + v[1], i)
    )


@cache
def convert(h, i):
    """Action on marked words, including the length-zero chain (W,Z)."""
    k, p, q = unpack(h)
    if k >= 5 or q == 5:
        return ()
    out = []
    for j, t in enumerate((p, q)):
        if t not in (2, 3):
            continue
        for r in range(2):
            c = rect.S[i][r][t - 2] * (-1 if j and not isodd(p) else 1)
            a, z = ep(k + 1, p if j else r, r if j else q)
            if c * z:
                out.append((a, c * z))
    return tuple(out)


for f in ("ep", "unpack", "odd", "weight", "convert"):
    setattr(rect, f, globals()[f])


@cache
def su_segment(v, t):
    """Exact weight counts for t factors of one decorated word."""
    if v[0] == 0:
        return (
            {(EMPTY, w): 1 for w in range(-t, t + 1, 2)}
            if v[-1] == 2 or t == 1
            else {(EMPTY, 0): 1}
        )
    if v == (1, 0, 0):
        return {
            (tuple(int(i in ix) for i in range(5)), 0): 1
            for ix in combinations(range(5), t)
        }
    if v == (1, 1, 1):
        return Counter(
            (tuple((i in a) + (i in b) for i in range(5)), 2 * strip - t)
            for strip in range(max(t - 5, 0), min(t, 5) + 1)
            for a in combinations(range(5), strip)
            for b in combinations(range(5), t - strip)
        )
    return Counter(
        (
            tuple(sum(i in a for a, h in w) for i in range(5)),
            sum(weight[h] for a, h in w),
        )
        for w in (combinations if odd[mark(*v)[0]] else combinations_with_replacement)(
            [(a, h) for a in combinations(range(5), v[0]) for h in mark(*v)], t
        )
    )


@cache
def mult(w, mu, tau):
    """Characteristic-zero multiplicities by the spatial and SL2 Weyl differences."""
    parts = [su_segment(v, t) for v, t in sorted(Counter(w).items())]

    @cache
    def coeff(v, i):
        if i == len(parts):
            return {0: 1} if not any(v) else {}
        out = Counter()
        for (a, k), s in parts[i].items():
            b = tuple(x - y for x, y in zip(v, a))
            if min(b) < 0:
                continue
            for strip, r in coeff(tuple(sorted(b, reverse=True)), i + 1).items():
                out[k + strip] += s * r
        return out

    s = Counter()
    for p in permutations(range(5)):
        v = tuple(x - i + j - tau[j] for i, (x, j) in enumerate(zip(mu, p)))
        if min(v) < 0:
            continue
        for k, u in coeff(tuple(sorted(v, reverse=True)), 0).items():
            s[k] += u * rect.parity(p)
    assert not any(v for k, v in s.items() if k % 2)
    h = Counter({k // 2: t - s[k + 2] for k, t in s.items() if k >= 0})
    assert all(n >= 0 for n in h.values())
    return +h


@cache
def highest(b, w, mu, gaps):
    """Free-column highest vectors in the coefficient of the spectator highest vector."""
    assert b == 0
    us = [
        list(combinations_with_replacement(mark(*v), t))
        for v, t in sorted(Counter(w).items())
    ]
    out = []
    for h0 in product(*us):
        labels = tuple(sorted(sum(h0, ())))
        E = {i for i in range(len(labels) - 1) if labels[i] == labels[i + 1]}
        lengths = tuple(t // 64 for t in labels)
        B = []
        for masks in rect.place(lengths, mu):
            if any(masks[i] + odd[labels[i]] > masks[i + 1] for i in E):
                continue
            B.append(tuple(32 * strip + m for strip, m in zip(labels, masks)))
        total = sum(weight[h] for h in labels)
        assert total % 2 == 0
        for j, h in rect.nullspace(rect.highcols(B, gaps)):
            out.append((B[j], {B[i]: u for i, u in h.items()}, total // 2))
    return out


rect.highest = highest


@cache
def paired(N, H, d0):
    """Paired Kostant weights, restoring the determinant cube. Keep signed rows."""
    out = []
    assert 0 <= H <= 5
    for chosen in rect.sh(H):
        J = tuple(i for i in range(8) if i not in chosen)
        assert chosen[0] <= 1
        for zz in combinations_with_replacement(range(N - 1), 4):
            z = zz[::-1]
            a = tuple(z[i // 2] + r - i + 3 for r, i in enumerate(chosen))
            if a[0] > N or sum(a) - 15 + H - sum(z) != d0:
                continue
            g = tuple(z[i // 2] + r + 5 - i for r, i in enumerate(J))
            out.append((z, chosen, g, a))
    return out


def paths(q, m, full):
    # full means that the ZZ singleton is still present.
    for ell in range(17, 20):
        for j in range(6):
            for s in range(3):
                for r in range(2):
                    budget = q - 19 - j - 2 * (ell - 17) - 2 * s - 4 * r
                    if budget < 0:
                        continue
                    for k in range(3):
                        zcount = 2 * m + 2 + j - k
                        for H in range(budget + 1):
                            # A ZZ singleton has no head and costs one unit.
                            for zz in range(min(5, budget - H) + 1 if full else 1):
                                for ws in marks(budget - H - zz):
                                    d0 = (
                                        q
                                        - ell
                                        - j
                                        - m
                                        + k
                                        - 2 * s
                                        - 4 * r
                                        - sum(t[0] - 1 for t in ws)
                                    )
                                    y = zcount - sum(t[2] for t in ws) - 2 * zz
                                    if 0 <= y <= 10:
                                        yield ell, j, s, r, k, H, ws, d0, zz, y


def room(w, N, t, strip):
    """A fixed strip of length strip and t free strips must reach (N^5)."""
    if w[0] > N or sum(w) + strip > 5 * N or strip > N - w[-1]:
        return False
    if t >= 5:
        return True
    if t < 4 and w[3 - t] != N:
        return False
    return w[4 - t] >= N - strip


def support(q, m, h, ls, full):
    N = 10 + h
    out = set()
    for ell, j, s, r, k, H, ws, d0, zz, y in paths(q, m, full):
        cols = tuple(sorted(tuple(v[0] for v in ws) + (zz,) + (1,) * s + (3,) * r))
        t = 1 + h + s + r
        for _, _, _, a in paired(N, H, d0):
            for b in range((y + 1) // 2, min(5, y) + 1):
                for w in pieri(a, cols + (b, y - b)):
                    if any(
                        room(u, N, t, strip) for u in pieri(w, (3,) * h) for strip in ls
                    ):
                        out.add((s, r, w))
    return sorted(out)


def tests():
    for h in range(6):
        N = 10 + h
        for m in range(7, 13):
            assert not support(24 - h, m, h, range((m - 7) % 2, N + 1, 2), True)
        for m in (-2, -1):
            low = support(22 - h, m, h, range(1 - m, N + 1, 2), True)
            if low:
                assert (h, m) == (3, -1)
                assert all(not s and not r and w[0] <= 6 for s, r, w in low)
                print("lower edge", h, m, len(low), "five rows")
        for m in (1, 3, 5, 7):
            rows = support(23 - h, m, h, (0,), False)
            C = Counter()
            for s, r, w in rows:
                if h == 0:
                    assert not s and not r and m in (1, 3)
                    C["scalar"] += 1
                    continue
                t = h + 1 + s + r
                assert t <= 5
                if w[5 - t] <= 7:
                    C["width"] += 1
                elif h >= 3:
                    assert w[5 - t] <= 8
                    C["five rows"] += 1
                elif h == 1:
                    if sum(w[: 6 - t]) + 2 < 10 * (6 - t):
                        C["quadratic excluded"] += 1
                    else:
                        assert not s and not r and m == 1
                        C["one quadratic"] += 1
                else:
                    assert h == 2 and not s and not r and m == 1
                    assert w == (10, 10, 8, 8, 8)
                    C["two quadratics"] += 1
            if rows:
                print("physical", h, m, sorted(C.items()))
    print("upper edge empty")


def spectator(N, deficit):
    """Horizontal scalar power tensored with the auxiliary complementary type."""
    if N == 10:
        if 0 <= deficit <= 10:
            yield (deficit, 0, 0, 0, 0)
    elif N == 11:
        for b in (1, 2, 3):
            for c in (0, 1):
                a = deficit - b - c - 2
                if 3 <= a <= 11:
                    yield (a, b, 1, 1, c)
    else:
        assert N == 12
        if deficit != 16:
            return
        for b in (2, 3, 4):
            for c in (0, 1, 2):
                a = deficit - 4 - b - 2 - c
                if 4 <= a <= 12:
                    yield (a, 4, b, 2, c)


def terms(q, m, N):
    for ell, j, s, r, k, H, ws, d0, zz, y in paths(q, m, False):
        if s or r:
            continue
        assert not zz
        w = tuple(sorted(ws + ((1, 1, 1),) * y + ((0, 0, 1),) * k + ((0, 0, 2),) * j))
        num = sum(t[0] for t in w)
        for z, chosen, g, a in paired(N, H, d0):
            mu = tuple(N - i for i in reversed(a))
            alpha = tuple(i - 3 for i in a)
            for tau in spectator(N, sum(mu) - num):
                if any(i < j for i, j in zip(mu, tau)):
                    continue
                V = mult(w, mu, tau)
                L = rect.spin(g)
                v = sum(V[i] * L[i] for i in V)
                if v:
                    yield tau, (ell, 0, w, H, d0, alpha, z, chosen, g, V, L, v)


def cycle(x, N, v):
    b = defaultdict(dict)
    for J, T in rect.outgoing(x, N, v):
        for (w, y), c in T.items():
            words = tuple(sorted(kind(z // 32) for z in w))
            rect.add(b[(words, J)], (w, y), c)
    return b


def rank(h, m):
    N = 10 + h
    groups = defaultdict(lambda: [[], []])
    for j, q in enumerate((22 - h, 23 - h)):
        for tau, x in terms(q, m, N):
            cost = tuple(sorted((p - n, z) for p, n, z in x[2]))
            groups[tau, x[0], x[6], cost][j].append(x)
    counts = []
    for (tau, _, _, _), (L, T) in sorted(groups.items()):
        V = []
        for x in T:
            for p, v in rect.invariants(x, N, tau):
                V.append((x, p, v))
        A = []
        for x in L:
            for p, v in rect.invariants(x, N, tau):
                full = cycle(x, N, v)
                coord = {}
                restored = defaultdict(dict)
                for j, (x1, p1, v1) in enumerate(V):
                    z = (x1[2], x1[7])
                    a = full.get(z, {}).get(p1, 0)
                    if a:
                        coord[j] = a
                        rect.axpy(restored[z], v1, a)
                assert dict(full) == dict(restored)
                A.append(coord)
        B = [rect.image(x, N, v) for x, p, v in V]
        for c in A:
            r = {}
            for i, v in c.items():
                rect.axpy(r, B[i], v)
            assert not r
        inc = len(A) - len(list(rect.nullspace(A)))
        ker = len(list(rect.nullspace(B)))
        assert ker == inc
        counts.append((inc, len(B), len(B) - ker))
    total = tuple(map(sum, zip(*counts))) if counts else (0, 0, 0)
    print("ranks", h, m, len(groups), total, flush=True)
    return total


if __name__ == "__main__":
    assert __debug__
    print("prime", rect.P)
    tests()
    for h, m, expected in (
        (0, 1, (2, 432, 430)),
        (0, 3, (0, 10, 10)),
        (1, 1, (0, 14, 14)),
        (2, 1, (0, 0, 0)),
    ):
        assert rank(h, m) == expected
