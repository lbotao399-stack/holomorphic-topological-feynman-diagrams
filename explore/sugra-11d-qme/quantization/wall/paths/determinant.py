"""Open paths in the first symmetric determinantal strand."""

from collections import defaultdict
from functools import cache
from itertools import product, combinations_with_replacement


# Endpoints 0,1 are even and 2,3 are odd. A path variable is encoded
# by its two ordered endpoints and one or two exterior jet indices.
# Monomials are sorted tuples of variables with the four commuting
# singleton bridges set to the chosen frame. Mixed derivatives are
# evaluated from equivariance before substituting the frame.
p = 1009
head = range(2)
tail = range(2, 4)
labels = range(4)
axes = range(5)
hor = range(4)
mixed = tuple(product(head, tail))
encode = {}
data = {}
odds = set()
bridges = set()


def par(a):
    return a >> 1


def cross(a, b):
    return -1 if par(a) and par(b) else 1


for ell in (1, 2):
    for a, b in combinations_with_replacement(labels, 2):
        if a == b and (ell + par(a)) % 2 == 0:
            continue
        for i in axes:
            for j in range(i + 1, 5) if ell == 2 else [-1]:
                k = len(data)
                data[k] = (a, b, i, j)
                encode[a, b, i, j] = k
                if (ell + par(a) + par(b)) % 2:
                    odds.add(k)
                if ell == 1 and a < 2 <= b:
                    bridges.add(k)


@cache
def literal(a, b, i, j=-1):
    s = 1
    if a > b:
        s = cross(a, b) * (1 if j < 0 else -1)
        a, b = b, a
    if j >= 0 and i > j:
        i, j = j, i
        s = -s
    if (a, b, i, j) not in encode:
        return -1, 0
    return encode[a, b, i, j], s


def unit(k):
    return {k: 1}


def add(out, x, z=1):
    if not z:
        return
    for k, v in x.items():
        s = (out.get(k, 0) + v * z) % p
        if s:
            out[k] = s
        else:
            out.pop(k, None)


def insert(k, m):
    if k in bridges:
        a, b, i, _ = data[k]
        return m, int(mixed[i] == (a, b)) if i < 4 else 0
    neg = False
    if k in odds:
        if k in m:
            return (), 0
        neg = sum(v < k and v in odds for v in m) % 2
    return tuple(sorted(m + (k,))), -1 if neg else 1


def multiply(poly, k, coef, out):
    if not coef:
        return
    for m, c in poly.items():
        u, s = insert(k, m)
        if s:
            out[u] = out.get(u, 0) + coef * s * c


def red(x):
    return {a: b % p for a, b in x.items() if b % p}


def erase(m, k):
    pos = m.index(k)
    s = -1 if k in odds and sum(a in odds for a in m[:pos]) % 2 else 1
    return m[:pos] + m[pos + 1 :], s * (1 if k in odds else m.count(k))


def derive(f, k):
    if k in bridges:
        a, b, i, j = data[k]
        return change_basis(f, mixed.index((a, b)), i)
    out = {}
    for m, c in f.items():
        if k in m:
            u, s = erase(m, k)
            out[u] = out.get(u, 0) + s * c
    return red(out)


@cache
def E_images(k, a, b):
    x, y, i, j = data[k]
    s = []
    if i == b:
        s.append(literal(x, y, a, j))
    if j == b:
        s.append(literal(x, y, i, a))
    return s


def change_basis(f, a, b):
    # Evaluate d/dB_(b,a) on the frame via the determinant character.
    out = {m: 8 * c for m, c in f.items()} if a == b else {}
    for m, c in f.items():
        for k in set(m):
            t = E_images(k, a, b)
            if not t:
                continue
            u, s = erase(m, k)
            for v, w in t:
                if w:
                    r, z = insert(v, u)
                    if z:
                        out[r] = out.get(r, 0) - c * s * w * z
    return red(out)


def second(f, k, other):
    # d/dl d/dk, with left derivatives on odd variables.
    if k in bridges and other not in bridges:
        k, other = other, k
    if other not in bridges:
        return derive(derive(f, k), other)
    a, b, i, j = data[other]
    t = mixed.index((a, b))
    if k in bridges:
        x, y, r, _ = data[k]
        w = mixed.index((x, y))
        v = change_basis(derive(f, other), w, r)
        if w == i:
            add(v, change_basis(f, t, r), -1)
        return v
    v = change_basis(derive(f, k), t, i)
    # Differentiate the replacement term in E_(t,i) f.
    x, y, r, d = data[k]
    if r == t:
        j, s = literal(x, y, i, d)
        if s:
            add(v, derive(f, j), -s)
    if d == t:
        j, s = literal(x, y, r, i)
        if s:
            add(v, derive(f, j), -s)
    return v


@cache
def col_images(k, a, b):
    x, y, i, j = data[k]
    s = []
    if x == b:
        s.append(literal(a, y, i, j))
    if y == b:
        v, w = literal(x, a, i, j)
        s.append((v, -w if par(x) and par(a) != par(b) else w))
    return [(v, w) for v, w in s if w]


def change_colour(f, a, b):
    out = {}
    for m, c in f.items():
        for k in set(m):
            t = col_images(k, a, b)
            if not t:
                continue
            u, s = erase(m, k)
            for v, w in t:
                r, z = insert(v, u)
                if z:
                    out[r] = out.get(r, 0) + c * s * w * z
    for k in bridges:
        for v, w in col_images(k, a, b):
            multiply(derive(f, k), v, w, out)
    return red(out)


def diag(f, a, b):
    x = change_colour(f, a, b)
    add(x, change_colour(f, b + 2, a + 2), -1)
    if a == b:
        add(x, f, -17)
    return x


def equations(f):
    for i, j in [(0, 0), (0, 1), (1, 0)]:
        yield diag(f, i, j)
    for i, j in mixed:
        yield change_colour(f, i, j)
    # The stabilizer of the frame, acting on its fifth column.
    for i in axes:
        yield change_basis(f, 4, i)


def basis():
    """At the frame, the fifth weight eight forces four singleton
    normals and four two-edge normals. Enumerate all three allocations."""

    HH = [
        encode[a, b, i, -1]
        for a, b in combinations_with_replacement(head, 2)
        for i in axes
    ]
    theta = [encode[2, 3, i, -1] for i in axes]
    D = [encode[0, 1, i, 4] for i in hor]
    mixed_doubles = [encode[a, b, i, 4] for a, b in mixed for i in hor]
    for d in combinations_with_replacement(D, 4):
        for k in HH:
            if data[k][2] != 4:
                yield tuple(sorted(tuple(t for t in HH if t != k) + (theta[4],) + d))
        for i in hor:
            yield tuple(sorted(tuple(HH) + (theta[4], theta[i]) + d))
    for d in combinations_with_replacement(D, 3):
        for k in mixed_doubles:
            yield tuple(sorted(tuple(HH) + (theta[4], k) + d))


def kernel(base, operation, debug=False):
    rows = defaultdict(dict)
    for j, f in enumerate(base):
        for i, g in enumerate(operation(f)):
            for k, v in g.items():
                if v % p:
                    rows[i, k][j] = v % p
    n = len(base)
    if debug:
        print("eq", len(rows), n, flush=True)
    if not rows:
        return base
    piv = {}
    for row in rows.values():
        while row:
            i = min(row)
            if i not in piv:
                z = pow(row[i], -1, p)
                piv[i] = {k: v * z % p for k, v in row.items()}
                break
            add(row, piv[i], -row[i])
    out = []
    for i in range(n):
        if i in piv:
            continue
        s = {i: 1}
        for k in sorted(piv, reverse=True):
            z = -sum(t * s.get(other, 0) for other, t in piv[k].items()) % p
            if z:
                s[k] = z
        x = {}
        for k, z in s.items():
            add(x, base[k], z)
        out.append(x)
    return out


def init():
    a = [unit(k) for k in basis()]
    print("raw", len(a), flush=True)
    for op in [
        lambda f: [diag(f, 0, 0)],
        lambda f: [diag(f, 0, 1), diag(f, 1, 0)],
        lambda f: [change_colour(f, i, j) for i, j in mixed],
    ]:
        a = kernel(a, op, True)
        print("surviving", len(a), sum(map(len, a)), flush=True)
    assert len(a) == 20 and all(not any(equations(f)) for f in a)
    return a


def orientations(a, b):
    return [(a, b, 1), (b, a, cross(a, b))]


@cache
def merge(k, other):
    # Split the two symmetric edges to record the ordered deleted pair
    # and the joined skew edge, with odd word shifts at the right.
    a0, b0, i, _ = data[k]
    c0, d0, j, _ = data[other]
    if i == j:
        return []
    out = defaultdict(int)
    for a, b, u in orientations(a0, b0):
        for c, d, v in orientations(c0, d0):
            s = u * v * cross(b, c) * (-1 if par(c) != par(d) else 1)
            if a > c:
                a1, c1 = c, a
                s *= -cross(a, c)
            else:
                a1, c1 = a, c
            if a1 == c1 and not par(a1):
                continue
            if a1 < 2 and c1 != a1 + 2:
                continue
            x, w = literal(b, d, i, j)
            if w:
                out[a1, c1, x] += s * w
    return [(a, c, x, s) for (a, c, x), s in out.items() if s]


def cap(f):
    out = defaultdict(dict)
    g = {}
    singles = [k for k in data if data[k][-1] == -1]
    for k, other in combinations_with_replacement(singles, 2):
        if k == other and k in odds:
            continue
        ops = merge(k, other)
        if not ops:
            continue
        r = second(f, k, other)
        if not r:
            continue
        for a, c, x, s in ops:
            h = s if k == other else 2 * s
            if a < 2:
                multiply(r, x, h, g)
            else:
                multiply(r, x, h, out[a, c])
    # Coordinates of R_(u,r) g
    rg = {}
    for u, r in mixed:
        key = (min(u + 2, r), max(u + 2, r))
        rg[u, r] = {}
        add(rg[u, r], out[key], 1 + int(u + 2 == r))
    return red(g), rg


def compress(r):
    return {(i, j, k): v for (i, j), x in r.items() if j - 2 >= i for k, v in x.items()}


def unpack(y):
    x = {k: {} for k in mixed}
    for (i, j, u), v in y.items():
        x[i, j][u] = v
        x[j - 2, i + 2][u] = v
    return x


def act(y):
    x = unpack(y)
    out = {}
    for i, j in mixed:
        if j - 2 < i:
            continue
        t = {}
        add(t, x[i, j], 20)
        for s in tail:
            add(t, change_colour(x[s - 2, j], s, i + 2))
            add(t, change_colour(x[i, s], s, j))
        out[i, j] = t
    return compress(out)


def inverse(b):
    if not b:
        return {}
    piv = {}
    vectors = []
    a = b
    for k in range(80):
        u = a.copy()
        coeff = {k: 1}
        while u:
            i = min(u)
            if i not in piv:
                z = pow(u[i], -1, p)
                piv[i] = (
                    {i: t * z % p for i, t in u.items()},
                    {j: t * z % p for j, t in coeff.items()},
                )
                break
            mult = -u[i]
            add(u, piv[i][0], mult)
            add(coeff, piv[i][1], mult)
        if not u:
            # This is the first linear dependence in a Krylov sequence.
            # Check it splits into distinct nonzero allowed integral roots.
            assert (
                sum(
                    sum(z * pow(r, i, p) for i, z in coeff.items()) % p == 0
                    for r in range(18, 55)
                )
                == k
            )
            w = {}
            for i, z in coeff.items():
                if i:
                    add(w, vectors[i - 1], -z * pow(coeff[0], -1, p))
            assert act(w) == b
            return w
        vectors.append(a)
        a = act(a)
    assert False


def projection(f):
    g, r = cap(f)
    w = unpack(inverse(compress(r)))
    for i, j in mixed:
        assert r[i, j] == change_colour(g, i, j)
    for i, j in mixed:
        assert w[i, j] == w[j - 2, i + 2]
    for a, b in mixed:
        add(g, change_colour(w[a, b], b, a), -1)
    for i, j in mixed:
        assert not change_colour(g, i, j)
    return g


def test():
    fs = init()
    pivots = []
    for i, f in enumerate(sorted(fs, key=len)):
        g = projection(f)
        count = len(g)
        for k, row in pivots:
            if k in g:
                add(g, row, -g[k])
        assert g
        k = min(g)
        z = pow(g[k], -1, p)
        pivots.append((k, {x: y * z % p for x, y in g.items()}))
        print("column", i + 1, "terms", count, "pivot", g[k], flush=True)
    print("rank", len(pivots), "of", len(fs))


if __name__ == "__main__":
    test()
