"""Integrated scalar comparison at determinant ten. See integrated.md."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations


def add(mu, r):
    for I in combinations(range(5), r):
        k = tuple(x + (i in I) for i, x in enumerate(mu))
        if tuple(sorted(k, reverse=True)) == k:
            yield k


def shapes(L):
    p = {(0,) * 5}
    for r in L:
        p = {x for mu in p for x in add(mu, r)}
    return p


@cache
def spin(b):
    """Branch to GL(2) with torus weights +1,-1, then subtract neighbours."""
    x, y, z = b
    weights = Counter()
    for i in range(y, x + 1):
        for j in range(z, y + 1):
            weights.update(range(j - i, i - j + 1, 2))
    assert all(weights[i] >= weights[i + 1] for i in range(x - z + 1))
    return Counter(
        {
            i: weights[i] - weights[i + 1]
            for i in range(x - z + 1)
            if weights[i] > weights[i + 1]
        }
    )


def parts(u, a=1):
    if u == 0:
        yield ()
    for i in range(a, min(5, u) + 1):
        for v in parts(u - i, i):
            yield (i,) + v


def marks(c):
    return [(c + 1 + r, r) for r in (-1, 0, 1) if c + 1 + r <= 5]


def allmarks(v):
    if not v:
        yield ()
        return
    for x in marks(v[0]):
        for p in allmarks(v[1:]):
            if len(v) == 1 or v[0] != v[1] or x <= p[0]:
                yield (x,) + p


@cache
def pieri(L):
    return shapes(tuple(sorted(L)))


@cache
def ktypes(a, B, h):
    """Restrict the eight shifted rows to the five chosen spatial rows.
    The other three leave at most one unassigned pair of equal parts.
    """
    for_ret = []
    for I in combinations(range(8), 5):
        if sum(I) - 10 != h:
            continue
        z = [None] * 4
        for r, i in enumerate(I):
            if z[i // 2] not in (None, a[r] + i - r):
                break
            z[i // 2] = a[r] + i - r
        else:
            if None in z:
                z[z.index(None)] = B - sum(v or 0 for v in z)
            if sum(z) != B or z[-1] < 0 or sorted(z, reverse=True) != z:
                continue
            t = tuple(
                z[j // 2] + 5 + i - j
                for i, j in enumerate(k for k in range(8) if k not in I)
            )
            for_ret.append((tuple(z), t, I))
    return for_ret


def spins(w):
    T = Counter({0: 1})
    for k, r in w:
        R = Counter()
        for j, x in T.items():
            if not r or (r == 1 and k % 2 == 0 or r == -1 and k % 2):
                R[j] += x
            if not r or (r == 1 and k % 2 or r == -1 and k % 2 == 0):
                for b in range(abs(j - 1), j + 2):
                    R[b] += x
        T = R
    return T


def groups(N, ell, v, h, spect=()):
    n = N - 3
    B = 5 * n + 15 - ell - sum(v) - len(v) - sum(spect)
    for w in allmarks(v):
        b = w.count((1, -1))
        if b > 5:
            continue
        other = tuple(x for x in w if x != (1, -1))
        L = tuple(sorted(spect + ((b,) if b else ()) + tuple(k for k, r in other)))
        S = spins(other)
        for mu in sorted(pieri(L)):
            a = tuple(n - i for i in reversed(mu))
            for z, t, I in ktypes(a, B, h):
                if spin(t) & S:
                    yield z, w, mu, t, I, spin(t) & S


def cases(N):
    for ell in range(17, (2 * N + 20) // 2 + 1):
        for v in (p for u in range(2 * N + 21 - 2 * ell) for p in parts(u)):
            m = 2 * N + 20 - 2 * ell - sum(v)
            for z in sorted({x[0] for x in groups(N, ell, v, m)}):
                yield ell, v, m, z


def masks(n, k):
    return [sum(1 << i for i in p) for p in combinations(range(n), k)]


def bits(n):
    while n:
        t = n & -n
        yield t.bit_length() - 1
        n -= t


@cache
def options_mark(c):
    out = []
    for k, r in marks(c):
        for i in range(4):
            for j in range(i, 4):
                if 1 - (i >> 1) - (j >> 1) != r:
                    continue
                if i == j and (k + 1 + (i >> 1) * (j >> 1)) % 2:
                    continue
                for w in masks(5, k):
                    out.append((k, i, j, w))
    return tuple(out)


def mc(k):
    return k[0] - 2 + (k[1] >> 1) + (k[2] >> 1)


def weight(i):
    return (1, -1, -1, 1)[i]


def cw(k):
    return weight(k[1]) + weight(k[2])


def holes(m):
    for h in masks(15, m):
        yield (
            h,
            sum(2 * (i % 3 - 1) for i in bits(h)),
            tuple(((h >> (3 * i)) & 7).bit_count() for i in range(5)),
        )


def block(r):
    for x in masks(8, r):
        yield (
            x,
            sum((i - 6) * 2 for i in bits(x) if i >= 5),
            tuple((x >> i) & 1 for i in range(5)),
        )


zero = (0,) * 5


@cache
def fits(v, rem, w, last):
    """Enforce both Cartan weights. Marks of odd cost anticommute."""
    if not v:
        return [()] if not w and rem == zero else []
    if (
        sum(rem) < sum(v)
        or sum(rem) > sum(v) + 2 * len(v)
        or min(rem) < 0
        or max(rem) > len(v)
        or abs(w) > 2 * len(v)
    ):
        return []
    out = []
    c = v[0]
    for x in options_mark(c):
        if last and (x < last or (c % 2 and x == last)):
            continue
        if x[0] > sum(rem) - sum(v[1:]):
            continue
        for i in bits(x[3]):
            if rem[i] == 0:
                break
        else:
            s = tuple(y - ((x[3] >> i) & 1) for i, y in enumerate(rem))
            z = x if len(v) >= 2 and v[1] == c else ()
            for t in fits(v[1:], s, w - cw(x), z):
                out.append((x,) + t)
    return out


def space(n, v, m, z, w=0):
    """Tensor monomials (hole mask, exterior coefficient mask, sorted marks)."""
    hres = n - z[-1]
    r = 2 * sum(i - z[-1] for i in z)
    assert r < 8
    for h, t, b in holes(m):
        for x, j, a in block(r):
            rem = tuple(hres + l - i for i, l in zip(a, b))
            for marks0 in fits(v, rem, w - t - j, ()):
                yield h, x, marks0


def sgn(b):
    return 1 - 2 * (b % 2)


def wedge(mask, i):
    b = 1 << i
    if mask & b:
        return 0, 0
    return mask | b, sgn((mask & (b - 1)).bit_count())


def repl(mask, j, i):
    if not mask >> j & 1 or mask >> i & 1:
        return 0, 0
    return mask ^ 1 << i ^ 1 << j, sgn(
        (mask & ((1 << max(i, j)) - (2 << min(i, j)))).bit_count()
    )


def order(k, i, j, w):
    if i < j:
        return (k, i, j, w), 1
    s = sgn(k + 1 + (i >> 1) * (j >> 1))
    if i == j and s < 0:
        return None, 0
    return (k, j, i, w), s


def replace(y, t, k):
    if not k:
        return None, 0
    c = mc(k)
    assert c == mc(y[t])
    w = list(y)
    del w[t]
    if c % 2 and k in w:
        return None, 0
    i = 0
    while i < len(w) and (mc(w[i]), w[i]) < (c, k):
        i += 1
    w.insert(i, k)
    return tuple(w), sgn(c * (i - t))


def es(h, x, y, p):
    """Simple spatial raising, including the dual action on omissions."""
    for a in range(3):
        j = 3 * p + a
        v, t = repl(h, j, j + 3)
        if t:
            yield (v, x, y), -t
    v, t = repl(x, p + 1, p)
    if t:
        yield (h, v, y), t
    for a, (k, i, j, w) in enumerate(y):
        u, t = repl(w, p + 1, p)
        if t:
            z, b = replace(y, a, (k, i, j, u))
            if b:
                yield (h, x, z), t * b


def cs(h, x, y):
    """Colour raising. The three exterior coefficient labels and holes
    transform in the same dual symmetric square.
    """
    for i in range(5):
        for a in (0, 1):
            v, t = repl(h, 3 * i + a, 3 * i + a + 1)
            if t:
                yield (v, x, y), -t * (a + 1)
    for a in (0, 1):
        v, t = repl(x, 5 + a, 6 + a)
        if t:
            yield (h, v, y), -t * (a + 1)
    for b, (k, i, j, w) in enumerate(y):
        for e, f, s in ((i, j, 1), (j, i, 0)):
            if e not in (1, 2):
                continue
            z = 0 if e == 1 else 3
            l, t = order(k, z if s else f, f if s else z, w)
            r, u = replace(y, b, l)
            if t * u:
                yield (h, x, r), t * u * sgn(e == 2)


def d0(h, x, y):
    """Replace one colour direction by one spatial direction."""
    for a in range(3):
        for i in range(5):
            z, t = wedge(h, 3 * i + a)
            v, c = repl(x, 5 + a, i)
            if t * c:
                yield (z, v, y), t * c


def d0t(h, x, y):
    """Transpose in the ordered exterior basis, leaving marks fixed."""
    for u in bits(h):
        i, a = divmod(u, 3)
        v, c = repl(x, i, 5 + a)
        if c:
            yield (h ^ 1 << u, v, y), sgn((h & ((1 << u) - 1)).bit_count()) * c


def d1(h, x, y):
    """Mixed joining with one mark. k is the word length, i,j the endpoints."""
    for l, (k, i, j, w) in enumerate(y):
        for e, f, q in ((i, j, 1), (j, i, sgn(k + 1 + (i >> 1) * (j >> 1)))):
            if e < 2:
                continue
            for u in range(2):
                a = e - 2 + u
                mult = 1 + int(e - 2 == u)
                for r in range(5):
                    v, c = wedge(w, r)
                    b, d = wedge(h, 3 * r + a)
                    if not (c and d):
                        continue
                    m, t = order(k + 1, u, f, v)
                    z, s = replace(y, l, m)
                    if s:
                        yield (b, x, z), c * d * q * t * s * mult


def weightcases(ell, v, m, z):
    return {
        tuple(k for k, r in w) for a, w, mu, t, I, T in groups(10, ell, v, m) if a == z
    }


def src(ell, v, m, z):
    w = weightcases(ell, v, m, z)
    return sorted(
        (h, x, y) for h, x, y in space(7, v, m, z) if tuple(a[0] for a in y) in w
    )


def coords(h, x):
    """No preimage monomial for the rectangular differential."""
    return all(not x >> (u // 3) & 1 or x >> (5 + u % 3) & 1 for u in bits(h))


def rows(data, stop=8):
    for t in range(stop):
        out = defaultdict(Counter)
        for i, (h, x, y) in enumerate(data):
            words = es(h, x, y, t) if t < 4 else (cs, d0, d0t, d1)[t - 4](h, x, y)
            for (a, b, w), s in words:
                if t == 7 and not coords(a, b):
                    continue
                out[(a, b, w)][i] += s
        yield from out.values()


def rank(rows, p):
    piv = {}
    for row in rows:
        d = {i: s % p for i, s in row.items() if s % p}
        while d:
            i = min(d)
            if i not in piv:
                inv = pow(d[i], -1, p)
                piv[i] = {j: s * inv % p for j, s in d.items()}
                break
            f = d[i]
            for j, s in piv[i].items():
                y = (d.get(j, 0) - s * f) % p
                if y:
                    d[j] = y
                elif j in d:
                    del d[j]
    return len(piv)


def image(data, op):
    out = Counter()
    for state, n in data.items():
        for y, c in op(*state):
            out[y] += n * c
    return Counter({x: s for x, s in out.items() if s})


def identities():
    # A pair of second actions on distinct factors cancels because
    # each action introduces a new exterior hole on the left.
    for c in range(1, 6):
        for word in options_mark(c):
            f = Counter({(0, 0, (word,)): 1})
            a = image(f, d1)
            assert not image(a, d1)
            assert image(a, cs) == image(image(f, cs), d1)
            for p in range(4):

                def spatial(h, x, y, p=p):
                    return es(h, x, y, p)

                assert image(a, spatial) == image(image(f, spatial), d1)
    for x in range(256):
        f = Counter({(0, x, ()): 1})
        a = image(f, d0)
        assert not image(a, d0)
        assert image(a, cs) == image(image(f, cs), d0)
        assert image(f, d0t) == Counter()  # no holes
        for state, coeff in a.items():
            assert image({state: 1}, d0t)[(0, x, ())] == coeff


def run():
    identities()
    print("integer identities on all single marks and all exterior coefficient masks")
    systems = list(cases(10))
    assert len(systems) == 9
    print("ell costs m paired-rows marked-lengths")
    for ell, v, m, z in systems:
        print(ell, v, m, z, sorted(weightcases(ell, v, m, z)))
    for p in (1009, 997):
        totals = [0, 0, 0]
        print("prime", p)
        print("ell cost m width diagonal-kernel joint-rank remainder")
        for ell, v, m, z in systems:
            data = src(ell, v, m, z)
            fits.cache_clear()
            width = len(data)
            assert width > 0
            nullity = width - rank(rows(data, 7), p)
            joint = rank(rows(data), p)
            print(ell, sum(v), m, width, nullity, joint, width - joint, flush=True)
            assert joint == width
            totals[0] += width
            totals[1] += nullity
            totals[2] += joint
        print("total", *totals)
        assert totals[1] == 15


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    run()
