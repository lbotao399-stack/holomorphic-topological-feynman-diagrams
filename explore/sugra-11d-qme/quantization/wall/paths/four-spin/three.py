"""Cap tests in the finite four-spinor comparison, including longer columns."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement

spatial = range(5)
Y = list(combinations(spatial, 2))
Z = list(combinations(spatial, 3))
mu = (3, 3, 3, 3, 2)


def minus(t, s):
    r = list(t)
    for i in s:
        r[i] -= 1
    return tuple(r)


def pairs(n, w=3):
    for xc in combinations(range(15), n):
        if sum(x % 3 - 1 for x in xc) != w:
            continue
        u = minus(mu, [x // 3 for x in xc])
        if min(u) >= 0:
            yield xc, u


def states():
    for n, d in [(12, 1), (10, 2)]:
        for xc, u in pairs(n):
            for ys in combinations_with_replacement(Y, d):
                if not any(minus(u, sum(ys, ()))):
                    if n == 12:
                        yield xc, (), ys
                    else:
                        yield xc, ys, ()


def rank(mat, p=1009):
    piv = {}
    for v in mat.values():
        v = {k: c % p for k, c in v.items() if c % p}
        while v:
            k = min(v)
            if k not in piv:
                x = pow(v[k], -1, p)
                piv[k] = {i: c * x % p for i, c in v.items()}
                break
            f = v[k]
            for i, c in piv[k].items():
                v[i] = (v.get(i, 0) - f * c) % p
                if not v[i]:
                    v.pop(i)
    return len(piv)


def index():
    for k in range(1, 6):
        for seq in combinations(range(5), k):
            for m in [-1, 0, 1] if k % 2 else [0]:
                yield seq, m, True
    for k in [2, 4]:
        for seq in combinations(range(5), k):
            yield seq, 0, False


data = list(index())
idx = {t: i for i, t in enumerate(data)}


def y(seq):
    return idx[(seq, 0, True)]


def z(seq, w):
    return idx[(seq, w, True)]


def d(seq):
    return idx[(seq, 0, False)]


odd = [len(k) % 2 for k, m, o in data]
wt = [m for k, m, o in data]


def orient(k, m):
    a, b = [(1, 1), (0, 1), (0, 0)][m + 1]
    yield a, b, 1
    yield b, a, (-1) ** (k + 1)


@cache
def join(i, j):
    x, m, _ = data[i]
    y, n, _ = data[j]
    if len(x) + len(y) > 5 or set(x).intersection(y):
        return None
    s = (-1) ** sum(a > b for a in x for b in y)
    word = tuple(sorted(x + y))
    k = len(word)
    coeff = 0
    for a, b, left_sign in orient(len(x), m):
        for c, d, r in orient(len(y), n):
            if b == c or (a == d and not k % 2):
                continue
            coeff += left_sign * r * (c - b) * (-1 if a > d and not k % 2 else 1)
    if coeff:
        return idx[(word, m + n, True)], s * coeff
    return None


def action(st):
    n = next((i for i, x in enumerate(st) if not data[x][2]), len(st))
    for i in range(n):
        x = st[i]
        if not odd[x]:
            yield tuple(sorted(st[:i] + st[i + 1 :] + (d(data[x][0]),))), 1
        for j in range(i + 1, n):
            y = st[j]
            a = join(x, y)
            if a is None:
                continue
            out, c = a
            rest = st[:i] + st[i + 1 : j] + st[j + 1 :]
            if odd[out] and out in rest:
                continue
            if odd[y]:
                c *= (-1) ** sum(odd[v] for v in st[i + 1 : j])
            if odd[out]:
                c *= (-1) ** sum(odd[v] for v in rest if x <= v < out)
            yield tuple(sorted(rest + (out,))), c


def source():
    for x, Ys, Ds in states():
        yield x + tuple(y(t) for t in Ys) + tuple(d(t) for t in Ds)
    for w in [-1, 0, 1]:
        for xs, u in pairs(11, 3 - w):
            for seq in Z:
                if not any(minus(u, seq)):
                    yield xs + (z(seq, w),)


def long_letters(st):
    return sum(len(data[x][0]) for x in st if len(data[x][0]) > 2)


def compute(first, depth, bound, expected):
    table = {s: {i: 1} for i, s in enumerate(first)}
    for _ in range(depth):
        nxt = defaultdict(lambda: defaultdict(int))
        for s, v in table.items():
            for t, w in action(s):
                if long_letters(t) > bound:
                    continue
                for k, n in v.items():
                    nxt[t][k] += w * n
        table = nxt
    r0 = rank(table)
    for a, st in enumerate(first):
        for i, x in enumerate(st):
            if odd[x] and wt[x] < 1 and x + 1 not in st:
                t = st[:i] + (x + 1,) + st[i + 1 :]
                table[t][a] += 1 - wt[x]
    r1 = rank(table)
    assert (r0, r1) == expected and r1 == len(first)
    print("caps", depth, "length bound", bound, "inputs", len(first), "ranks", r0, r1)


compute(
    [x + tuple(y(t) for t in ds) for x, _, ds in states() if len(x) == 12], 9, 0, (6, 6)
)
compute([s for s in source() if long_letters(s) == 0], 7, 0, (162, 165))
compute([s for s in source() if long_letters(s) == 3], 7, 4, (80, 84))


# The three-head cover into the first relation.
def parity(w):
    return (-1) ** sum(a > b for i, a in enumerate(w) for b in w[i + 1 :])


def norm(st):
    oo = []
    for w, a, b in st:
        if len(w) % 2:
            if (w, a, b) in oo:
                return 0, ()
            oo.append((w, a, b))
    return parity(oo), tuple(sorted(st))


def oriented(x):
    w, a, b = x
    yield w, a, b, 1
    yield w, b, a, (-1) ** (len(w) + 1)


def eps(i, j):
    return int(i == 0 and j == 2) - int(i == 2 and j == 0)


def standard(w, a, b):
    c = parity(w)
    if a > b:
        a, b = b, a
        c *= (-1) ** (len(w) + 1)
    if a == b and len(w) % 2 == 0:
        return 0, ()
    return c, (tuple(sorted(w)), a, b)


@cache
def pair(x, y):
    out = Counter()
    for v, a, b, c in oriented(x):
        for w, i, j, d in oriented(y):
            if len(set(v + w)) != len(v) + len(w) or not eps(b, i):
                continue
            z, u = standard(v + w, a, j)
            if z:
                out[u] += z * c * d * eps(b, i)
    return list(out.items())


def caps(st):
    for i, x in enumerate(st):
        v, a, b = x
        if len(v) % 2 == 0 and eps(a, b):
            c, t = norm(st[:i] + ((v, -1, -1),) + st[i + 1 :])
            if c:
                yield t, c * eps(a, b)
        if a < 0:
            continue
        for j in range(i + 1, len(st)):
            y = st[j]
            if y[1] < 0:
                continue
            for z, f in pair(x, y):
                h = (-1) ** (len(y[0]) * sum(len(k[0]) for k in st[i + 1 : j]))
                c, t = norm(st[:i] + (z,) + st[i + 1 : j] + st[j + 1 :])
                if c:
                    yield t, c * h * f


def op(st, i):
    for j, (v, a, b) in enumerate(st):
        if a != i and b != i:
            continue
        f, u = standard(v, 1 - i, b) if a == i else standard(v, a, 1 - i)
        if f:
            c, t = norm(st[:j] + (u,) + st[j + 1 :])
            if c:
                yield t, c * f * (1 + (a == b))


def apply(v, op, *args):
    w = Counter()
    for st, c in v.items():
        for t, d in op(st, *args):
            w[t] += c * d
    return {k: z for k, z in w.items() if z}


def proj(v, m=3):
    for i in range(1, 10):
        w = apply(v, op, 1)
        if not w:
            break
        z = Counter({k: y * (i * (2 * m + 1 + i)) for k, y in v.items()})
        z.subtract(apply(w, op, 0))
        v = {s: c for s, c in z.items() if c}
    assert not apply(v, op, 1)
    return v


def three_head():
    tab = {}
    for i, seq in enumerate(combinations(range(5), 3)):
        inp = tuple(
            ((k,), a, b)
            for k in range(5)
            for a, b in ((0, 0), (0, 1), (0, 2) if k in seq else (1, 1))
        )
        v = {inp: 1}
        for _ in range(3):
            v = apply(v, caps)
        tab[i] = proj(v)
    r = rank(tab)
    assert r == len(tab) == 10
    print("three-head cover", len(tab), "rank", r)


three_head()


# The two-column types with u>8, in the range q<=11.
def long_column_states(n, a, s, m, b):
    assert m in (0, 1)
    triples = [(z(t, w),) for t in Z for w in (-1, 0, 1)] if m else [()]
    for zz in triples:
        labels = sum((data[i][0] for i in zz), ())
        for xs, u in pairs(n, b - sum(wt[i] for i in zz)):
            for yy in combinations_with_replacement(Y, a):
                for dd in combinations_with_replacement(Y, s):
                    if not any(minus(u, sum(yy + dd, ()) + labels)):
                        yield (
                            xs + tuple(y(t) for t in yy) + zz + tuple(d(t) for t in dd)
                        )


def long_columns():
    global mu
    cases = [
        (5, 11, 1, [(10, 1, 0, 0)], 1),
        (5, 12, 2, [(10, 0, 1, 0), (8, 2, 0, 0), (9, 0, 0, 1)], 41),
        (5, 13, 1, [(9, 0, 0, 1)], 3),
        (5, 13, 3, [(8, 1, 1, 0), (6, 3, 0, 0), (7, 1, 0, 1)], 268),
        (5, 14, 2, [(7, 1, 0, 1)], 31),
        (6, 14, 2, [(8, 0, 0, 1)], 6),
    ]
    for h, u, v, types, count in cases:
        mu = tuple((17 - h + 4 - i) // 5 for i in spatial)
        b = (u - v) // 2
        first = [st for form in types for st in long_column_states(*form, b)]
        print("long column", h, u, v, mu, end=" ")
        compute(first, 17 - u - v, 3, (count, count))


def long_tails():
    for u, v in [(12, 2), (13, 3)]:
        total = 18 + 17 - u + v + 1
        mu0 = tuple((total // 2 + 4 - i) // 5 for i in spatial)
        table = {}
        for x12 in combinations(spatial, 17 - u):
            for x13 in combinations(spatial, v + 1):
                if any(minus(mu0, tuple(spatial) + x12 + x13)):
                    continue
                inp = tuple(
                    ((i,), 0, j)
                    for i in spatial
                    for j in range(3)
                    if j == 0 or (j == 1 and i in x12) or (j == 2 and i in x13)
                )
                f = {inp: 1}
                for _ in range(v + 1):
                    f = apply(f, caps)
                table[inp] = proj(f, (u - v) // 2)
        r = rank(table)
        assert r == len(table) == v - 1
        print("long tail", u, v, mu0, "inputs", len(table), "rank", r)


long_columns()
long_tails()
