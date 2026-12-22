"""One Clifford action on two leading directions and two remaining directions."""

import sys
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, prod

P = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
assert __debug__ and P in (997, 1009)


def add(a, b, t=1):
    if t % P:
        for i, y in b.items():
            v = (a.get(i, 0) + y * t) % P
            if v:
                a[i] = v
            else:
                a.pop(i, None)
    return a


def put(a, i, x):
    if x:
        x = (a.get(i, 0) + x) % P
        if x:
            a[i] = x
        else:
            a.pop(i, None)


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


# Species 0,1,2 mean 11,12,22. Species -1 denotes an ordinary trace.
word = []
for j in (1, 3, 2, 4):
    for slots in combinations(range(4), j):
        for h in (0, 1, 2) if j % 2 else (1, -1):
            word.append((slots, h))
idx = {x: i for i, x in enumerate(word)}
odd = [len(x) % 2 for x, t in word]
weight = [1 - t if t >= 0 else 0 for x, t in word]
opened = [t >= 0 for x, t in word]
close = [idx[slots, -1] if t == 1 and not len(slots) % 2 else -1 for slots, t in word]


def orient(m, k):
    x, y = ((0, 0), (0, 1), (1, 1))[m]
    yield x, y, 1
    yield y, x, (-1) ** (k + 1)


@cache
def join(i, j):
    u, m = word[i]
    v, b = word[j]
    if min(m, b) < 0 or set(u).intersection(v):
        return None
    t = tuple(sorted(u + v))
    sign = (-1) ** sum(x > y for x in u for y in v)
    w = 0
    for x, y, z in orient(m, len(u)):
        for a, h, f in orient(b, len(v)):
            if y == a or x == h and not len(t) % 2:
                continue
            w += z * f * (a - y) * (-1 if x > h and not len(t) % 2 else 1)
    if w:
        return idx[t, m + b - 1], w * sign
    return None


def capraw(s):
    # All exterior columns precede the even words. Move both chosen
    # columns to the front and sort the joined word back into place.
    for i, x in enumerate(s):
        if not opened[x]:
            continue
        if close[x] >= 0:
            yield tuple(sorted(s[:i] + s[i + 1 :] + (close[x],))), 1
        for j in range(i + 1, len(s)):
            y = s[j]
            q = join(x, y)
            if not q:
                continue
            w, c = q
            rest = s[:i] + s[i + 1 : j] + s[j + 1 :]
            if odd[w] and w in rest:
                continue
            if odd[x]:
                c *= (-1) ** i
            if odd[y]:
                c *= (-1) ** (j - 1)
            if odd[w]:
                c *= (-1) ** sum(z < w for z in rest)
            yield tuple(sorted(rest + (w,))), c


@cache
def move(x, i, j):
    u, h = word[x]
    if i not in u or j in u:
        return None
    return idx[tuple(sorted((set(u) - {i}) | {j})), h], (-1) ** sum(
        i < a < j for a in u
    )


def lower(s, i, j):
    a = {}
    for k, x in enumerate(s):
        m = move(x, i, j)
        if not m:
            continue
        y, t = m
        rest = s[:k] + s[k + 1 :]
        if odd[y] and y in rest:
            continue
        if odd[y]:
            t *= (-1) ** (k + sum(z < y for z in rest))
        put(a, tuple(sorted(rest + (y,))), t)
    return a


# Core monomials use directions 1 and 2. Enumerate the rest independently.
tails = [i for i, (u, v) in enumerate(word) if max(u) >= 2]


@cache
def tail(k, l, j=0):
    if k == l == 0:
        return [()]
    if min(k, l) < 0:
        return []
    out = []
    for m in range(j, len(tails)):
        x = tails[m]
        for w in tail(k - (2 in word[x][0]), l - (3 in word[x][0]), m + odd[x]):
            out.append((x,) + w)
    return out


@cache
def cores():
    out = defaultdict(list)
    for k in range(64):
        t = tuple(i for i in range(6) if k >> i & 1)
        out[sum((1 if i < 3 else -1) for i in t)].append(t)
    return out


@lru_cache(16)
def sets(w):
    z = defaultdict(list)
    if min(w) < 0:
        return z
    for r in tail(w[2], w[3]):
        M = w[0] - sum(0 in word[i][0] for i in r)
        N = w[1] - sum(1 in word[i][0] for i in r)
        for s in cores()[M - N]:
            d = M - sum(i < 3 for i in s)
            g = s + r
            n = sum(weight[i] for i in g)
            b = sum(opened[i] for i in g)
            for y in range(d + 1):
                z[n, b + y].append(
                    tuple(
                        sorted(g + (idx[(0, 1), 1],) * y + (idx[(0, 1), -1],) * (d - y))
                    )
                )
    return z


def move_one(w, i, j):
    return tuple(x + (a == i) - (a == j) for a, x in enumerate(w))


@cache
def char(w):
    # Weyl alternation on four rows
    out = defaultdict(int)
    for perm in permutations(range(4)):
        sign = (-1) ** sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        u = tuple(w[i] + perm[i] - i for i in range(4))
        if min(u) < 0:
            continue
        for k, v in sets(u).items():
            out[k] += sign * len(v)
    return out


@cache
def dimension(w):
    # The last two directions are retained together, at the given weight.
    out = defaultdict(int)
    m, n, a, b = w
    for j in range(min(a, b) + 1):
        for key, d in char((m, n, a + b - j, j)).items():
            out[key] += d
    return out


@cache
def quot(k, n, p):
    w = (head1, head2, k, passive)
    L = {}
    if (n, p) not in sets(w):
        return (), L
    for i, j in ((0, 1), (1, 2), (1, 3)):
        for s in sets(move_one(w, i, j))[n, p]:
            pivot(lower(s, i, j), L)
    basis = tuple(s for s in sets(w)[n, p] if s not in L)
    assert dimension(w)[n, p] == len(basis), (w, n, p, dimension(w)[n, p], len(basis))
    return basis, L


def pr(k, n, p, v):
    return reduceby(v, quot(k, n, p)[1])


def cap(k, n, p, v):
    a = {}
    for s, t in v.items():
        for x, y in capraw(s):
            put(a, x, t * y)
    return pr(k, n, p - 1, a)


def insert(k, n, p, v, b):
    out = {}
    x = 6 + b
    for s, t in v.items():
        if x not in s:
            put(out, tuple(sorted((x,) + s)), t * (-1) ** sum(i < x for i in s))
    return pr(k + 1, n + 1 - b, p + 1, out)


def cpow(k, n, p, v, q):
    for r in range(p, p - q, -1):
        v = cap(k, n, r, v)
        if not v:
            return {}
    return v


@cache
def free(k, n, p, N=16):
    a = N + 1 - p
    B, _ = quot(k, n, p)
    rel = {}
    for v in quot(k, n, a)[0]:
        assert pivot(cpow(k, n, a, {v: 1}, a - p), rel), (
            head1,
            head2,
            k,
            passive,
            n,
            p,
            N,
        )
    assert rel.keys() <= set(B)
    return tuple(v for v in B if v not in rel), rel


def basis(k):
    for n in range(-8, 9):
        m = 8 + n
        for p in range(abs(n), min(m, 16 - m) + 1):
            for s in free(k, n, p)[0]:
                yield n, p, s


def d(k, n, p, s, identity=False):
    # X11 - [C,X12] + [C,[C,X22]]/2, modulo the simultaneous action.
    ans = {}
    for b, c in [(-1, 1)] if identity else [(0, 1), (1, -1), (2, pow(2, -1, P))]:
        out = defaultdict(dict)
        if identity:
            out[p] = {s: 1}
            m, l = 8 + n, n
        for j in range(b + 1):
            # The input has T power 8+n-p. Split C before/after the insertion.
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


def check(kmax):
    # All incoming images are reduced in trace coordinates. Carry each
    # outgoing column through the coordinate change on the middle term.
    incoming = []
    for k in range(kmax + 1):
        A = set(basis(k))
        I, L = {}, {}
        target = set(basis(k + 1))
        for u in sorted(A):
            e = d(k, *u, identity=True)
            assert e.keys() <= A
            z = d(k, *u)
            assert z.keys() <= target
            assert pivot_pair(e, dict(z), I)
            pivot(z, L)
        for v in incoming:
            assert not pivot_pair(v, {}, I)
        print(
            "test",
            head1,
            head2,
            k,
            passive,
            len(A),
            len(target),
            len(incoming),
            len(L),
            len(A) - len(L) - len(incoming),
            flush=True,
        )
        assert len(A) == len(L) + len(incoming)
        incoming = list(L.values())


def reset():
    quot.cache_clear()
    free.cache_clear()


def restriction(x):
    count = 0
    for p in range(9):
        for n in range(-p, p + 1):
            B, R = free(x, n, p)

            def test(z, p=p, n=n):
                out = {}
                for t in range(max(0, p - 7), min(2, p - abs(n)) + 1):
                    y = cpow(x, n, p, dict(z), t)
                    y = reduceby(y, free(x, n, p - t, N=14)[1])
                    add(out, {(t, y0): w for y0, w in y.items()})
                return out

            assert all(not test(z) for z in R.values())
            L = {}
            for s in B:
                assert pivot(test({s: 1}), L)
            count += len(L) * (17 - 2 * p)

    return count


# The remaining test uses independent spatial and endpoint exterior
# orders on directions 0..3. A word is (ordered directions, endpoints).
def diff(w, u):
    return tuple(x - (j in u) for j, x in enumerate(w))


def forms(w, slots, tail):
    if not any(w):
        yield ()
        return
    for j, (u, v) in enumerate(slots):
        if 3 in v and not tail:
            continue
        z = diff(w, u)
        if min(z) >= 0:
            for t in forms(z, slots[j:], tail - (3 in v)):
                yield ((u, v),) + t


def source():
    # Four first-head singletons. At most one further unit can be lost
    # from the twice-first-head bound. These are ordinary endpoint labels.
    X = tuple(((i,), (0, 0)) for i in range(4))
    words = tuple(((i,), (0, j)) for i in range(3) for j in (1, 2, 3))
    Ys = tuple((u, (0, j)) for u in combinations(range(3), 2) for j in (1, 2, 3))
    others = [()] + [
        (((i,), v),)
        for i in range(3)
        for v in combinations_with_replacement((1, 2, 3), 2)
    ]
    others += [(((0, 1, 2), (0, j)),) for j in range(4)]
    out = defaultdict(list)
    for a in range(4, 7):
        for s in combinations(words, a):
            if sum(3 in v for u, v in s) > 1:
                continue
            for t in others:
                R = X + s + t
                w = (9, 9, 2, 1)
                for u, v in R:
                    w = diff(w, u)
                if min(w) < 0 or sum(w) % 2:
                    continue
                h = sum(v.count(0) for u, v in R)
                q = sum(v.count(3) for u, v in R)
                if h + sum(w) // 2 != 19 or q > 1:
                    continue
                for z in forms(w, Ys, 1 - q):
                    F = tuple(sorted(R + z))
                    k = tuple(sum(v.count(j) for u, v in F) for j in range(4))
                    assert k[0] == 19 and k[3] <= 1
                    out[k].append(F)
    return out


def sign(s):
    t = [x for x in s if len(x[0]) % 2]
    if len(set(t)) != len(t):
        return 0
    return (-1) ** sum(x > y for j, x in enumerate(t) for y in t[j + 1 :])


def replace(s, k, i, j, z=0):
    a = {}
    for r, x in enumerate(s):
        u = x[k]
        for w, l in enumerate(u):
            if l != i:
                continue
            h = u[:w] + (j,) + u[w + 1 :]
            p = 1
            if k == 0 or len(x[0]) % 2 == 0:
                if len(set(h)) != len(h):
                    continue
                p = (-1) ** sum(a > b for n, a in enumerate(h) for b in h[n + 1 :])
            y = x[:k] + (tuple(sorted(h)),) + x[k + 1 :]
            t = s[:r] + (y,) + s[r + 1 :]
            put(a, (z, tuple(sorted(t))), p * sign(t))
    return a


def cover_orient(u, x):
    yield x[0], x[1], 1
    yield x[1], x[0], (-1) ** (len(u) + 1)


def cover(s):
    # Pair the first and last endpoint labels, retaining the terms
    # without cycles. All signs are computed before sorting the words.
    a = {}
    for i, (u, x) in enumerate(s):
        for j in range(i + 1, len(s)):
            v, y = s[j]
            if set(u) & set(v):
                continue
            both = tuple(sorted(u + v))
            g = (-1) ** (
                sum(f > e for f in u for e in v)
                + len(v) * sum(len(z) for z, k in s[i + 1 : j])
            )
            for m, r, c in cover_orient(u, x):
                for h, n, d in cover_orient(v, y):
                    if (r, h) not in ((0, 3), (3, 0)):
                        continue
                    if m == n and not len(both) % 2:
                        continue
                    q = c * d * g * (1 if r == 0 else -1)
                    if m > n and not len(both) % 2:
                        q = -q
                    st = (
                        s[:i]
                        + ((both, tuple(sorted((m, n)))),)
                        + s[i + 1 : j]
                        + s[j + 1 :]
                    )
                    put(a, (0, tuple(sorted(st))), q * sign(st))
    return a


def third_level():
    tab = source()
    print("all", sum(map(len, tab.values())))
    for k in sorted(tab):
        _, x, y, t = k
        u, v = 17 - x, y - 1
        if t != 1 or min(v, u - v) < 0 or u + v > 16 or (u + v) % 2:
            continue
        L = {}
        for j in (1, 2):
            for s in tab[19, x - (j == 1), y - (j == 2), 0]:
                pivot(replace(s, 1, 0, j), L)
        initial = len(L)
        assert initial == len(tab[19, x - 1, y, 0]) + len(tab[19, x, y - 1, 0])
        R = {}
        for s in tab[k]:
            z = {}
            for l in range(2):
                for j in (1, 2, 3):
                    z.update(replace(s, l, j, j - 1, 3 * l + j))
            pivot(dict(z), R)
            z.update(cover(s))
            pivot(z, L)
        assert len(tab[k]) == len(L) - initial
        print("third", k, len(tab[k]), len(R), initial, len(L) - initial)


def counts(k, N):
    total = cap = 0
    for p in range(N // 2 + 1):
        for n in range(-p, p + 1):
            B, L = free(k, n, p, N)
            total += len(B) * (N + 1 - 2 * p)
            cap += len(L) * (N + 1 - 2 * p)
    return total, cap


if __name__ == "__main__":
    third_level()
    for head1, head2, k, passive in [
        (8, 7, 2, 0),
        (8, 7, 1, 1),
        (9, 7, 1, 0),
        (8, 8, 1, 0),
        (9, 8, 0, 0),
        (8, 7, 0, 0),
    ]:
        print("first", head1, head2, k, passive, *counts(k, 16), flush=True)
        reset()
    for head1, head2, kmax in [
        (8, 6, 2),
        (7, 5, 2),
        (9, 6, 1),
        (8, 7, 1),
        (8, 5, 1),
        (7, 6, 1),
        (8, 8, 0),
        (9, 7, 0),
        (7, 7, 0),
        (9, 5, 0),
        (6, 6, 0),
    ]:
        passive = 0
        for x in range(kmax + 1):
            size = counts(x, 16)[0]
            counts(x, 14)
            assert size == restriction(x)
            print("detected", head1, head2, x, size, flush=True)
        check(kmax)
        reset()
        if kmax:
            passive = 1
            check(kmax - 1)
            reset()
