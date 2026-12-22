"""One-axis momentum complex on (9,9,k), including the first metric jet."""

import sys
from collections import defaultdict
from functools import cache, lru_cache
from itertools import permutations, product
from math import comb, prod

P = int(sys.argv[1]) if len(sys.argv) == 2 else 1009
assert P in (1009, 997)


def bits(i):
    while i:
        b = i & -i
        yield b.bit_length() - 1
        i -= b


def add(a, b, t=1):
    if t % P:
        for i, q in b.items():
            z = (a.get(i, 0) + q * t) % P
            if z:
                a[i] = z
            elif i in a:
                del a[i]
    return a


def scaled(a, t):
    return add({}, a, t)


def reduceby(a, L):
    out = {}
    while a:
        i = max(a)
        if i in L:
            add(a, L[i], -a[i])
        else:
            out[i] = a.pop(i)
    return out


def pivot(a, L):
    while a:
        i = max(a)
        if i in L:
            add(a, L[i], -a[i])
        else:
            L[i] = scaled(a, pow(a[i], -1, P))
            return True
    return False


def upd(t, i, s):
    return t[:i] + (t[i] + s,) + t[i + 1 :]


def adj(i):
    a, b = divmod(i, 3)
    return tuple(1 + (x == a) - (x == b) for x in range(3))


@cache
def singles(n):
    out = defaultdict(list)
    # Nine singletons, then three triples in the exterior word.
    for x in range(4096):
        q = [sum(j // 3 == i or j >= 9 for j in bits(x)) for i in range(3)]
        if sum(1 - i % 3 for i in bits(x)) != n:
            continue
        out[x.bit_count()].append((x, tuple(q)))
    return out


@lru_cache(20)
def sets(w, n, j):
    out = defaultdict(list)
    if min(w) < 0:
        return out
    for a in range(8) if j else [-1]:
        e = adj(a) if j else (0, 0, 0)
        q = tuple(x - y for x, y in zip(w, e))
        if min(q) < 0:
            continue
        for b, U in singles(n).items():
            for x, v in U:
                y = [r - s for r, s in zip(q, v)]
                if min(y) < 0 or sum(y) % 2:
                    continue
                dy = [sum(y) // 2 - k for k in y]
                if min(dy) < 0:
                    continue
                for Y in product(*(range(d + 1) for d in dy)):
                    D = tuple(i - y for i, y in zip(dy, Y))
                    p = b + sum(Y)
                    out[p].append((x, Y, D, a))
    return out


def lower(s, i):
    # The 8 marked coordinates are matrix units modulo the identity, twisted by det.
    x, Y, D, a = s
    for q in bits(x & (7 << (3 * i))):
        if not (x >> (q + 3)) & 1:
            yield (
                (x - (1 << q) + (1 << (q + 3)), Y, D, a),
                (-1) ** ((x >> (q + 1) & 3).bit_count()),
            )
    if Y[i + 1]:
        yield (x, upd(upd(Y, i, 1), i + 1, -1), D, a), -Y[i + 1]
    if D[i + 1]:
        yield (x, Y, upd(upd(D, i, 1), i + 1, -1), a), -D[i + 1]
    if a >= 0:
        for b, z in (
            (a + 3, 1) if a // 3 == i else (-1, 0),
            (a - 1, -1) if a % 3 == i + 1 else (-1, 0),
        ):
            if not z:
                continue
            if b == 8:
                for u in (0, 4):
                    yield (x, Y, D, u), -z
            else:
                yield (x, Y, D, b), z


@cache
def quot(k, n, p, j=1):
    w = 9, 9, k
    L = {}
    for i in (0, 1):
        mu = upd(upd(w, i, 1), i + 1, -1)
        for s in sets(mu, n, j)[p]:
            a = {}
            for x, y in lower(s, i):
                add(a, {x: y})
            pivot(a, L)
    basis = tuple(s for s in sets(w, n, j)[p] if s not in L)
    # Verify the characteristic-zero dimension independently of the pivots.
    dim = 0
    for perm in permutations(range(3)):
        sign = (-1) ** sum(perm[i] > perm[u] for i in range(3) for u in range(i + 1, 3))
        shifted = tuple(w[i] - i + perm[i] for i in range(3))
        dim += sign * len(sets(shifted, n, j)[p])
    assert dim == len(basis)
    return basis, L


def capraw(s):
    # Close Y. Join a singleton to Y. Join two singletons.
    x, Y, D, a = s
    for i in range(3):
        if Y[i]:
            yield (x, upd(Y, i, -1), upd(D, i, 1), a), Y[i]
            for u in bits(x & (7 << (i * 3))):
                v = u % 3 + 9
                if not (x >> v) & 1:
                    yield (
                        (x - (1 << u) + (1 << v), upd(Y, i, -1), D, a),
                        Y[i]
                        * (-1)
                        ** ((x >> (u + 1) & ((1 << (v - u - 1)) - 1)).bit_count()),
                    )
        for t in range(3):
            u = (i + 1) % 3 * 3 + t
            v = (i + 2) % 3 * 3 + 2 - t
            if (x >> u) & 1 and (x >> v) & 1:
                g = (-pow(2, -1, P)) if t == 1 else 1
                z = (-1) ** (
                    (x & ((1 << u) - 1)).bit_count()
                    + (x & ((1 << v) - 1)).bit_count()
                    + (u < v)
                )
                yield (x - (1 << u) - (1 << v), upd(Y, i, 1), D, a), g * z


def pr(k, n, p, v, j=1):
    return reduceby(v, quot(k, n, p, j)[1])


def cap(k, n, p, v, j=1):
    a = {}
    for s, t in v.items():
        for x, y in capraw(s):
            add(a, {x: y}, t)
    return pr(k, n, p - 1, a, j)


def insert(k, n, p, v, b):
    # New singleton in spatial direction three, of species 11, 12 or 22.
    a = {}
    for (x, Y, D, e), t in v.items():
        i = 6 + b
        if (x >> i) & 1:
            continue
        a[x + (1 << i), Y, D, e] = t * (-1) ** ((x & ((1 << i) - 1)).bit_count())
    return pr(k + 1, n + 1 - b, p + 1, a)


def cpow(k, n, p, v, q, j=1):
    for t in range(p, p - q, -1):
        v = cap(k, n, t, v, j)
        if not v:
            return {}
    return v


@cache
def free(k, n, p, j=1, N=16):
    a = N + 1 - p
    B, _ = quot(k, n, p, j)
    rel = {}
    for v in quot(k, n, a, j)[0]:
        assert pivot(cpow(k, n, a, {v: 1}, a - p, j), rel)
    assert rel.keys() <= set(B)
    return tuple(v for v in B if v not in rel), rel


def basis(k):
    for n in range(-8, 9):
        m = 8 + n
        for p in range(abs(n), min(m, 16 - m) + 1):
            for s in free(k, n, p)[0]:
                yield n, p, s


def d(k, n, p, s, identity=False):
    ans = {}
    for b, c in [(-1, 1)] if identity else [(0, 1), (1, -1), (2, pow(2, -1, P))]:
        out = defaultdict(dict)
        if identity:
            out[p] = {s: 1}
            m, l = 8 + n, n
        for j in range(b + 1):
            # raw input has T power 8+n-p, binomial split C into before/after
            v = {p: {s: 1}}
            m = 8 + n
            l = n
            for h in range(b + 1):
                if h == j:
                    v = {u + 1: insert(k, l, u, z, b) for u, z in v.items()}
                    l += 1 - b
                    m += 1
                else:
                    H = defaultdict(dict)
                    for u, z in v.items():
                        if m - u:
                            add(H[u], z, (m - u) * (17 - u - m))
                        add(H[u - 1], cap(k + (h > j), l, u, z))
                    v = {u: z for u, z in H.items() if z}
                    m -= 1
            assert m == 8 + l
            for u, z in v.items():
                add(out[u], z, c * (-1) ** j * comb(b, j))
        # Output coordinates are the traces on all primitive quotients.
        for p0, z in out.items():
            for r in range(p0, abs(l) - 1, -1):
                if r <= min(m, 16 - m):
                    w = reduceby(dict(z), free(k + 1 - identity, l, r)[1])
                    t = prod(range(p0 - r + 1, m - r + 1)) * prod(
                        range(17 - m - r, 17 - p0 - r)
                    )
                    add(ans, {(l, r, v): x for v, x in w.items()}, t)
                z = cap(k + 1 - identity, l, r, z)
                if not z:
                    break
    return ans


def sizes(k, j, N):
    counts = [0, 0]
    for p in range(N // 2 + 1):
        for n in range(-p, p + 1):
            B, R = free(k, n, p, j, N)
            counts[0] += (N + 1 - 2 * p) * len(B)
            counts[1] += (N + 1 - 2 * p) * len(R)
    print(
        "N",
        N,
        "mark",
        j,
        "k",
        k,
        "quotient",
        counts[0],
        "injective relations",
        counts[1],
        flush=True,
    )
    return counts[0]


def restriction():
    count = 0
    for p in range(9):
        for n in range(-p, p + 1):
            B, R = free(0, n, p)

            def test(z, p=p, n=n):
                out = {}
                for t in range(max(0, p - 7), min(2, p - abs(n)) + 1):
                    y = cpow(0, n, p, dict(z), t)
                    y = reduceby(y, free(0, n, p - t, N=14)[1])
                    add(out, {(t, y0): w for y0, w in y.items()})
                return out

            assert all(not test(z) for z in R.values())
            L = {}
            for s in B:
                assert pivot(test({s: 1}), L)
            count += len(L) * (17 - 2 * p)
    print("detected via 14+2", count)
    return count


def pivot_pair(e, z, I):
    # Eliminate in the middle coordinates, carrying the outgoing value z.
    while e:
        a = max(e)
        if a in I:
            u, v = I[a]
            add(z, v, -e[a])
            add(e, u, -e[a])
        else:
            c = pow(e[a], -1, P)
            I[a] = scaled(e, c), scaled(z, c)
            return True
    assert not z
    return False


def complex_test():
    # Incoming and outgoing rank in the zero weight of the stabilizer.
    ranks = []
    incoming = []
    for k in (0, 1):
        A = list(basis(k))
        I, L = {}, {}
        target = set(basis(k + 1))
        for u in A:
            e = d(k, *u, identity=True)
            assert e.keys() <= set(A)
            z = d(k, *u)
            assert z.keys() <= target
            assert pivot_pair(e, dict(z), I)
            if k == 0:
                incoming.append(dict(z))
            pivot(z, L)
        if k == 1:
            for v in incoming:
                assert not pivot_pair(v, {}, I)
            print("zero composites", len(incoming))
        print("k", k, "domain", len(A), "target", len(target), "rank", len(L))
        ranks.append(len(L))
    assert (len(list(basis(0))), len(A), *ranks) == (66, 438, 66, 372)
    assert sum(ranks) == len(A)
    print("cohomology", len(A) - sum(ranks))


if __name__ == "__main__":
    assert __debug__
    print("prime", P)
    sizes(1, 0, 16)
    size = sizes(0, 1, 16)
    sizes(0, 1, 14)
    assert restriction() == size
    for k in (1, 2):
        sizes(k, 1, 16)
    complex_test()
