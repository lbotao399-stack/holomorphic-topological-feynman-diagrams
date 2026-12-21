"""Map rank three with transverse rank two. Count after one shear and all shear brackets."""

from collections import Counter, defaultdict
from itertools import product


def double(u, p, c, d):
    # Reflection trace and dimensions for the two exterior and two symmetric powers.
    w = {0: 1}
    tr = 1
    for i in (u, p):
        if i == 2:
            tr *= -1
        elif i == 1:
            tr = 0
            v = defaultdict(int)
            for a, b in w.items():
                v[a - 1] += b
                v[a + 1] += b
            w = v
    for i in (c, d):
        tr *= int(i % 2 == 0)
        v = defaultdict(int)
        for a, b in w.items():
            for k in range(-i, i + 1, 2):
                v[a + k] += b
        w = v
    return w.get(0, 0), tr


def letters():
    # Each tuple is a label, excess, two geometric weights, string weight,
    # exterior flag and the sign of a transverse reflection.
    for p in range(2, 14):
        yield "V", 2 * p - 3, -2, p + 1, 0, 1, 1
    for p, q in product(range(14), range(7)):
        if p + 2 * q >= 2:
            yield "H", 2 * p + 4 * q - 3, 2 * q, p - 1, int(p <= 2), 1, 1
    for q, l in product(range(7), range(14)):
        if 2 * q + l >= 2:
            yield "T", 4 * q + 2 * l - 3, 2 * (q + l), -l - 2, -int(l <= 2), 1, -1
    for l, m in product(range(14), repeat=2):
        if l + m >= 3:
            yield "B", 2 * (l + m) - 4, 2 * l - 2, 2 * m - l, m - l, 0, (-1) ** m
    yield from [
        ("thetaY", 3, 2, -1, -1, 1, 1),
        ("thetaT", 3, 0, 2, 1, 1, -1),
        ("XX", 2, 0, 1, 0, 0, -1),
        ("YT", 2, 0, 0, 0, 0, -1),
        ("ZT", 2, 2, -2, 0, 0, -1),
    ]


def positive(maxe=23):
    g = [{} for _ in range(maxe + 1)]
    g[0][0, 0, 0, 0] = (1, 1)
    for name, e, x, z, wt, odd, sg in letters():
        if e > maxe:
            continue
        for r in range(maxe, e - 1, -1) if odd else range(e, maxe + 1):
            for (h, i, j, n), (a, b) in g[r - e].items():
                key = (h + int(name not in ("V", "H", "T", "B")), i + x, j + z, n + wt)
                c, d = g[r].get(key, (0, 0))
                g[r][key] = (a + c, sg * b + d)
    return g


def remaining():
    # u,p count the two exterior doublets. v,s flag the B and E letters.
    # c,d count the symmetric doublets. The missing line at u=p=1
    # is the symplectic pairing, odd under reflection.
    g = {}
    for u, p, v, s in product(range(3), range(3), range(2), range(2)):
        if (s == 0 and u + p > 2) or (s == 1 and u + p < 2):
            continue
        a = u + p + v + s
        for c in range((17 + a) // 2 + 1):
            for d in range((17 + a) // 2 + 1 - c):
                dim, tr = double(u, p, c, d)
                if u == p == 1:
                    remove, sign = double(0, 0, c, d)
                    dim -= remove
                    tr += sign
                if not dim:
                    continue
                x = -u + p - 2 * v - c + d
                z = u - 2 * p + 2 * v - s + 2 * c - d
                wt = u - p + (v - s) * int(u + p == 2) + c - d
                key = (16 + a - 2 * c - 2 * d, c + d, x, z, wt)
                i, j = g.get(key, (0, 0))
                g[key] = (i + dim, j + (-1) ** s * tr)
    return g


def count():
    P = positive()
    rem = remaining()
    print("blocks", sum(map(len, P)), len(rem))
    out = Counter()
    poles = Counter()
    tot = 0
    partial = Counter()
    for (e0, l, bx, bz, wt), (f, g) in rem.items():
        for d in (0, 1):
            e = e0 + d
            if e < 0:
                continue
            for (h, x, z, w), (m, n) in P[e].items():
                a = x + bx - 10
                b = z + bz - 5
                if a % 2 or 3 * a + 2 * b < 6:
                    continue
                raw = f * m
                tr = g * n * (-1) ** (b % 2)
                assert (raw + tr) % 2 == 0
                dim = (raw + tr) // 2
                if not dim:
                    continue
                for t in (0, 1):
                    # d is the required shear degree. t equals d on a retained
                    # weight and 1-d for the adjacent weight subtracted.
                    a0 = a + 2 * t
                    b0 = b - 3 * t
                    low = max(1, 1 + a0 // 2)
                    high = (b0 + 2 * a0 - 1) // 2
                    if high < low:
                        continue
                    ways = high - low + 1
                    u = w + wt + a0
                    if d == t:
                        tot += ways * dim
                    if not d and u < 2 * t:
                        continue
                    if d and u > 2 * (t - 1):
                        continue
                    sign = 1 if t == d else -1
                    out[h + l] += sign * ways * dim
                    poles[b + 3 * a // 2] += sign * ways * dim
                    partial[d, t] += ways * dim
    print("raw", tot)
    print("differential", sorted(partial.items()))
    print("by l", sorted(out.items()))
    print("by pole", sorted(poles.items()))
    print("total", sum(out.values()))
    assert tot == 3132419 and [out[i] for i in range(4)] == [46055, 23015, 2804, 67]
    assert sum(out.values()) == sum(poles.values()) == 71941


def check_strings():
    seen = set()
    for p, q in product(range(3), range(7)):
        if not 2 <= p + 2 * q <= 13:
            continue
        r, l = q + p - 1, 2 - p
        assert r >= 0 and 2 * r + l == p + 2 * q
        assert (r, l) not in seen
        seen.add((r, l))
    assert seen == {
        (r, l) for r, l in product(range(7), range(3)) if 2 <= 2 * r + l <= 13
    }
    print("paired horizontal and vertical generators", len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    check_strings()
    count()
