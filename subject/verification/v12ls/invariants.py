"""Trace-word coordinates at finite colour and projected operator matrices."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product

from flint import fmpq, nmod_mat
from operator_ls import (
    charge,
    code,
    coeff,
    kind,
    moves,
    odd,
    ordered,
    q0,
    q1,
    qm,
    theta,
)
from operator_ls import t as generators


def types(s):
    n, c, p, q, size = s
    letters = [
        (code(f, 4 * i + j) // 8, theta(f), charge(f), i, j)
        for f in range(8)
        for i in range(p + 1)
        for j in range(q + 1)
        if (i + j or f < 7)
    ]
    letters.sort()

    def rec(a, n, c, p, q, k, w):
        if not k:
            if n == p == q == 0 and not c % 3:
                yield w
            return
        for j in range(a, len(letters)):
            tag, m, d, r, t = letters[j]
            if m <= n <= m + 3 * (k - 1) and r <= p and t <= q:
                yield from rec(j, n - m, c - d, p - r, q - t, k - 1, w + (tag,))

    yield from rec(0, n, c, p, q, size, ())


def sign(w):
    return sum(odd(8 * i) for i in w) % 2


@cache
def word(w):
    for i in range(1, len(w)):
        r = w[i:] + w[:i]
        if r < w:
            return False

    return True


def group(w, prev=()):
    if not w:
        yield ()
    for k in range(2, len(w) + 1):
        a = w[:k]
        if a < prev or not word(a):
            continue
        for post in group(w[k:], a):
            yield (a,) + post


def traces(t):
    return sorted(g for w in set(permutations(t)) for g in group(w))


@cache
def basis(s):
    return {w: traces(w) for w in types(s)}


def products(p, q):
    out = defaultdict(int)
    for w, x in p.items():
        for v, y in q.items():
            u, s = ordered(w + v)
            if s:
                out[u] += s * x * y
    return {w: v for w, v in out.items() if v}


paths = [[] for _ in range(3)]
for i, M in enumerate(generators):
    for a, n in product(range(3), repeat=2):
        if M[a, n]:
            paths[a].append((n, i, int(M[a, n])))


@cache
def trace(w):
    out = defaultdict(int)

    def rec(a, b, idx, m, s):
        if idx == len(w):
            if a == b:
                v, e = ordered(m)
                if e:
                    out[v] += s * e
            return
        for j, i, c in paths[b]:
            if idx + 1 == len(w) and j != a:
                continue
            rec(a, j, idx + 1, m + (8 * w[idx] + i,), s * c)

    for a in range(3):
        rec(a, a, 0, (), 1)
    return {w: v for w, v in out.items() if v}


def expand(w):
    r = trace(w[0])
    for f in w[1:]:
        r = products(r, trace(f))
    return r


roots = [(1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1), (0, 0), (0, 0)]


@cache
def chars(n, par):
    f = combinations if par else combinations_with_replacement
    return Counter((sum(i for i, j in w), sum(j for i, j in w)) for w in f(roots, n))


@cache
def dim(shape):
    c = {(0, 0): 1}
    for d, o in shape:
        v = defaultdict(int)
        for (i, j), x in c.items():
            for (p, q), y in chars(d, o).items():
                v[i + p, j + q] += x * y
        c = v
    for a, b in roots[:3]:
        v = c.copy()
        for (i, j), x in c.items():
            v[i + a, j + b] -= x
        c = v
    return c[0, 0]


def shape(t):
    return tuple(sorted((k, odd(i * 8)) for i, k in Counter(t).items()))


P = 2147483647


def pivots(M):
    R, d = M.rref()
    return [next(i for i in range(R.ncols()) if R[j, i]) for j in range(d)]


def rep(t):
    order = sorted(Counter(t).items(), key=lambda kv: (odd(kv[0] * 8), kv[1], kv[0]))
    keys = {tag: (48 if odd(tag * 8) else 0) + i for i, (tag, n) in enumerate(order)}
    return tuple(sorted(keys[tag] for tag in t)), keys


def data(t):
    # Compute the exact dimension first, then find a minor of that size.
    m = dim(shape(t))
    if not m:
        return [], {}
    columns = traces(t)
    entries = defaultdict(dict)
    for j, c in enumerate(columns):
        for k, v in expand(c).items():
            entries[tuple(i % 8 for i in k)][j] = v
        if len(t) > 5:
            trace.cache_clear()
    allkeys = sorted(entries, key=lambda x: (len(entries[x]), x))
    r = min(len(allkeys), 5 * m)
    while True:
        sample = (
            allkeys[:r]
            if r == len(allkeys)
            else [allkeys[j * len(allkeys) // r] for j in range(r)]
        )
        M = nmod_mat(r, len(columns), P)
        for i, key in enumerate(sample):
            for j, v in entries[key].items():
                M[i, j] = v
        cs = pivots(M)
        if len(cs) == m:
            break
        assert r < len(allkeys), (t, m, len(cs), len(columns))
        r = min(len(allkeys), 2 * r)
    rs = pivots(M.transpose())
    probes = [sample[i] for i in rs]
    lookup = {v: i for i, v in enumerate(cs)}
    coords = {
        key: tuple((lookup[i], v) for i, v in row.items() if i in lookup)
        for key, row in entries.items()
    }
    return probes, coords


@cache
def records(t):
    return data(t)


class Space:
    def __init__(self, sect):
        self.sect = sect
        self.bytype = {}
        self.probes = []
        self.tags = set()
        self.pairs = set()
        for t in types(sect):
            st, rename = rep(t)
            if not dim(shape(st)):
                continue
            probes, _ = records(st)
            self.tags.update(t)
            self.pairs.update(combinations(t, 2))
            order = sorted(range(len(t)), key=lambda i: rename[t[i]])
            self.bytype[t] = (len(self.probes), st, order)
            for row in probes:
                self.probes.append(
                    tuple(sorted(8 * t[k] + col for k, col in zip(order, row)))
                )
        self.n = len(self.probes)

    def coord(self, w):
        t = tuple(i // 8 for i in w)
        if t not in self.bytype:
            return
        start, st, order = self.bytype[t]
        for i, v in records(st)[1].get(tuple(w[j] % 8 for j in order), ()):
            yield start + i, v


def undo0(space):
    inv = defaultdict(list)
    for f in sorted(space.tags):
        for g in range(8 * f, 8 * f + 8):
            for pair, z, key in moves(g):
                inv[pair].append(((g,), z * coeff[key]))
    return inv


def undo1(space):
    inv = defaultdict(list)
    for ta, tb in sorted(space.pairs):
        for i, j in product(range(8), repeat=2):
            g = 8 * ta + i
            h = 8 * tb + j
            if h < g or h == g and odd(g):
                continue
            tab = defaultdict(fmpq)
            for pair, z in qm(g, h):
                tab[pair] += z / 2
            if g != h:
                for pair, z in qm(h, g):
                    tab[pair] += (-1 if odd(g) and odd(h) else 1) * z / 2
            for pair, z in tab.items():
                if z:
                    inv[pair].append(((g, h), z))
    return inv


def pull(tags, output):
    for pair in set(combinations(output, 2)):
        if pair not in tags:
            continue
        rest = list(output)
        for x in pair:
            rest.remove(x)
        rest = tuple(rest)
        _, eps = ordered(pair + rest)
        for insert, z in tags[pair]:
            w, s = ordered(insert + rest)
            if s:
                # d_left(g) d_left(h) removes h first, hence reverse insert order.
                if len(insert) == 2 and all(odd(i) for i in insert):
                    s = -s
                k = w.count(insert[0])
                if len(insert) == 2:
                    k *= w.count(insert[1]) - (insert[0] == insert[1])
                yield w, (s * eps * k) * z


def derive(space, target, one=False):
    tags = undo1(space) if one else undo0(space)
    result = []
    for output in target.probes:
        row = defaultdict(fmpq)
        for word, value in pull(tags, output):
            for j, a in space.coord(word):
                row[j] += a * value
        result.append({j: v for j, v in row.items() if v})
    return result


def direct(space, target, one=False):
    B = [{} for _ in target.probes]
    for t, (start, st, order) in space.bytype.items():
        probes, table = records(st)
        cols = [{} for _ in probes]
        for colors, row in table.items():
            w = tuple(sorted(8 * t[i] + c for i, c in zip(order, colors)))
            for j, v in row:
                cols[j][w] = v
        for j, v in enumerate(cols):
            out = q1(v) if one else q0(v)
            for i, key in enumerate(target.probes):
                if key in out:
                    B[i][start + j] = out[key]
    return B


def sections(n, p):
    k = n - 2
    return [
        (n - 3 * r, 0, p + r, r, k + x)
        for r, x in [(0, -1), (0, 0), (0, 1), (1, -1), (1, 0), (2, -2), (2, -1)]
    ]


def translate(space, target):
    rows = []
    for word in target.probes:
        value = defaultdict(fmpq)
        for g in sorted(set(word)):
            a, t = kind(g)
            if not t // 4 or a == 7 and t == 4:
                continue
            h = code(a, t - 4, g % 8)
            rest = list(word)
            rest.remove(g)
            _, sg = ordered([g] + rest)
            w, sh = ordered([h] + rest)
            if sh:
                for j, e in space.coord(w):
                    value[j] += e * sg * sh * w.count(h)
        rows.append({j: v for j, v in value.items() if v})
    return rows
