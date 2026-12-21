"""Joint shear and translation transport on the supported quadratic slice."""

import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod

from mixed import dims, run_replay
from nonlinear import nonlinear

p = 1009


def orient(seq):
    return (-1) ** sum(seq[i] > seq[j] for i, j in combinations(range(len(seq)), 2))


# ghosts A+, A-, C+, C-, E. Forms uv,uy,vy,ut,vt,yt,zt,zu,zv,zy. Translations dv,du,dy,dt,dz.
charges = [-1, 1, -1, 1, 0, 0, 1, -1, 1, -1, 0, 0, 1, -1, 0, 1, -1, 0, 0, 0]
xs = [-1, -1, 1, 1, 0, 0, -1, -1, 1, 1, 0, 2, 1, 1, 0, 1, 1, 2, 0, 0]
zs = [1, 1, -2, -2, -1, 1, 2, 2, -1, -1, 0, -2, 0, 0, 1, 0, 0, -1, 2, 1]
mirror = [1, 0, 3, 2, 4, 0, 2, 1, 4, 3, 5, 6, 8, 7, 9, 1, 0, 2, 3, 4]
sign = [-1, -1, 1, 1, -1, -1, -1, -1, 1, 1, -1, -1, -1, -1, 1, -1, -1, 1, -1, 1]
U, W, Y, T, Z = range(5)
A, B, C, D, E, S, V = range(7)
forms = [(U, W), (U, Y), (W, Y), (U, T), (W, T), (Y, T), (Z, T), (Z, U), (Z, W), (Z, Y)]
tr = [W, U, Y, T, Z]
# matrix tuples: vector component, coordinate label, coefficient, normal label (3 denotes constant).
fields = [
    [(W, Z, 2, 3), (W, Y, 4, 0), (W, T, 2, 1), (Y, U, -1, 3)],
    [(U, Z, 2, 3), (U, Y, 4, 0), (U, T, 2, 1), (Y, W, -1, 3)],
    [(W, Y, -2, 1), (W, T, -4, 2), (T, U, 1, 3)],
    [(U, Y, -2, 1), (U, T, -4, 2), (T, W, 1, 3)],
    [(Y, Y, -1, 1), (Y, T, -2, 2), (T, Z, 1, 3), (T, Y, 2, 0), (T, T, 1, 1)],
    [(T, Y, 1, 3)],
    [(Y, Z, 1, 3), (Y, Y, -2, 0), (Y, T, -1, 1), (T, T, 2, 0)],
]
# cochain action on h* = minus transpose of infinitesimal action.
ha = {
    E: [(A, A, -1, 1), (C, A, -2, 0), (A, C, 2, 2), (C, C, 1, 1)],
    S: [(C, A, -1, 3)],
    V: [(A, A, -2, 0), (A, C, 1, 1), (C, C, 2, 0)],
}
for entry in ha.values():
    entry += [(i + 1, j + 1, k, l) for i, j, k, l in entry]
transport = [
    [(7, (p + 1) // 2, 3)],
    [(8, (p + 1) // 2, 3)],
    [(9, 2, 0), (6, 1, 1)],
    [(9, 1, 1), (6, 2, 2)],
    [(9, 1, 3)],
]


@lru_cache(None)
def reflect(w):
    h, q, t, n = w
    L = h + tuple(v + 5 for v in q) + tuple(v + 15 for v in t)
    H = [mirror[v] for v in h]
    Q = [mirror[v + 5] for v in q]
    R = [mirror[v + 15] for v in t]
    sg = prod(sign[u] for u in L) * orient(H) * orient(R) * (-1) ** (n[1] + 1)
    return sg, (tuple(sorted(H)), tuple(sorted(Q)), tuple(sorted(R)), n)


def norm(w, sg):
    s, v = reflect(w)
    if w == v and s != sg:
        return 0, w
    if v < w:
        return s * sg, v
    return 1, w


@lru_cache(None)
def core(h, q, t):
    L = h + tuple(v + 5 for v in q) + tuple(v + 15 for v in t)
    if sum(charges[v] for v in L):
        return None
    x = sum(xs[v] for v in L)
    z = sum(zs[v] for v in L)
    assert x % 2 == 0
    return len(h) - 2 * len(q) - 3 * len(t), z + 3 * x // 2, x // 2


def row(w, sg):
    h, q, t, n = w
    y = core(h, q, t)
    if not y:
        return None
    g, v, i = y
    i = i - n[0] + n[2]
    return g, v - 3 - sum(n), sg * (-1) ** (i % 2), i


def bases(level, v0):
    for j in range(level + 1):
        for u in range(6):
            for h, q, t in product(
                combinations(range(5), u),
                combinations_with_replacement(range(10), level - j),
                combinations(range(5), j),
            ):
                y = core(h, q, t)
                if not y:
                    continue
                _g, v, _i = y
                r = v - v0 - 3
                if r < 0:
                    continue
                for a in range(r + 1):
                    for b in range(r + 1 - a):
                        w = h, q, t, (a, b, r - a - b)
                        for sg in [1, -1]:
                            if norm(w, sg) == (1, w):
                                yield row(w, sg), w


def multiply(w, j):
    if j == 3:
        return w
    h, q, t, n = w
    if not n[j]:
        return None
    r = list(n)
    r[j] -= 1
    return h, q, t, tuple(r)


@lru_cache(None)
def coeffaction(v, q, t):
    out = []
    for r, l, c, f in fields[v]:
        for i, s in enumerate(q):
            a, b = forms[s]
            if a != r and b != r:
                continue
            a, b = l if a == r else a, l if b == r else b
            if a == b:
                continue
            d = c
            if (a, b) not in forms:
                a, b, d = b, a, -d
            q1 = q[:i] + (forms.index((a, b)),) + q[i + 1 :]
            out.append((d, f, tuple(sorted(q1)), t))
        for i, s in enumerate(t):
            if tr[s] != l:
                continue
            t1 = t[:i] + (tr.index(r),) + t[i + 1 :]
            if len(t1) != len(set(t1)):
                continue
            out.append((-c * orient(t1), f, q, tuple(sorted(t1))))
    return out


def ghost(v, w):
    h, q, t, n = w
    for r, s, c, f in ha[v]:
        if r not in h:
            continue
        i = h.index(r)
        h1 = h[:i] + (s,) + h[i + 1 :]
        if len(h1) != len(set(h1)):
            continue
        yield c * orient(h1), multiply((tuple(sorted(h1)), q, t, n), f)


def dh(w):
    h, q, t, n = w
    if E in h:
        for a, b in [(A, D), (B, C)]:
            if a in h or b in h:
                continue
            h1 = h[:-1] + (a, b)
            yield -2 * (-1) ** (len(h) - 1) * orient(h1), (tuple(sorted(h1)), q, t, n)
    if E not in h:
        for c, z in ghost(E, w):
            if z:
                h1, q, t, n1 = z
                yield c * (-1) ** len(h1), (h1 + (E,), q, t, n1)
    for v in range(5):
        if v in h:
            continue
        h1 = (v,) + h
        for c, f, q1, t1 in coeffaction(v, q, t):
            yield c * orient(h1), multiply((tuple(sorted(h1)), q1, t1, n), f)
    for i, s in enumerate(t):
        for j, c, f in transport[s]:
            yield (
                c * (-1) ** (i + len(h)),
                multiply((h, tuple(sorted(q + (j,))), t[:i] + t[i + 1 :], n), f),
            )


def act(v, w):
    h, q, t, n = w
    yield from ghost(v, w)
    for c, f, q1, t1 in coeffaction(v, q, t):
        yield c, multiply((h, q1, t1, n), f)
    a, b, c = n
    if v == S:
        if b:
            yield a + 1, (h, q, t, (a + 1, b - 1, c))
        if c:
            yield 2 * (b + 1), (h, q, t, (a, b + 1, c - 1))
    if v == V:
        if a:
            yield -4 * (a + 1) - 2 * (b + 1) + 4 * (c + 1), (h, q, t, (a - 1, b, c))
        if b >= 2:
            yield -(c + 1), (h, q, t, (a, b - 2, c + 1))


def apply(v, op, sg):
    out = Counter()
    for w, a in v.items():
        for c, u in op(w):
            if u is None:
                continue
            x, y = norm(u, sg)
            out[y] += a * x * c
    return {k: v % p for k, v in out.items() if v % p}


def add(v, w, c):
    for key, a in w.items():
        x = (v.get(key, 0) + c * a) % p
        if x:
            v[key] = x
        else:
            v.pop(key, None)


def reducecol(P, v, w=None):
    while v:
        u = min(v)
        c = v[u]
        if u not in P:
            z = pow(c, -1, p)
            P[u] = (
                {k: a * z % p for k, a in v.items()},
                {k: a * z % p for k, a in w.items()} if w else None,
            )
            return 1
        a, b = P[u]
        add(v, a, -c)
        if w is not None:
            add(w, b, -c)
    return 0


def compute(level, v0, keep=None):
    kernels = defaultdict(list)
    images = defaultdict(dict)
    for (k, v, g, t), w in bases(level, v0):
        if keep is not None and (k, g) not in keep and (k + 1, g) not in keep:
            continue
        sg = g * (-1) ** (t % 2)
        x = apply({w: 1}, dh, sg)
        if not all(row(l, sg) == (k + 1, v, g, t) for l in x):
            print("bad degree", (k, v, g, t), w, [(row(l, sg), l) for l in x])
            raise ValueError
        dx = apply(x, dh, sg)
        if dx:
            print("bad d2", sg, w, x, dx)
            raise ValueError
        for u, s in [(S, -sg), (V, sg)]:
            lhs = apply(x, lambda a, u=u: act(u, a), s)
            rhs = apply(apply({w: 1}, lambda a, u=u: act(u, a), s), dh, s)
            if lhs != rhs:
                print("bad comm", u, sg, w, lhs, rhs)
                raise ValueError
        y = {w: 1}
        if not reducecol(images[k + 1, v, g, t], x, y):
            kernels[k, v, g, t].append(y)
    return kernels, images


# A quiver of vector spaces indexed by t has an interval decomposition.
# Compute the ranks of all composites of S and invert the interval counts.
def singular(level, v0, keep=None):
    kernels, images = compute(level, v0, keep)
    ranks = Counter()
    mint = min((key[-1] for key in kernels), default=0)
    for (k, v, g, t), K in kernels.items():
        if keep is not None and (k, g) not in keep:
            continue
        sg = g * (-1) ** (t % 2)
        for ell in range(t, mint - 1, -1):
            if not K:
                break
            P = images[k, v, g, ell].copy()
            z = sum(reducecol(P, x.copy()) for x in K)
            if not z:
                break
            ranks[k, v, g, t, ell] = z
            K = [apply(x, lambda a: act(S, a), -sg) for x in K]
            sg = -sg
    bins = Counter()
    for (k, v, g, hi, lo), r in list(ranks.items()):
        dim = (
            r
            - ranks[k, v, g, hi + 1, lo]
            - ranks[k, v, g, hi, lo - 1]
            + ranks[k, v, g, hi + 1, lo - 1]
        )
        if dim:
            assert dim > 0
            bins[k, v, g, lo, hi] += dim
    return bins


# Compute actual basis representatives of the coefficient cohomology.
# Test the dual normal multiplication maps and both residual shears.
def classes(h, g, top, depth):
    pivots = {}
    basis = defaultdict(list)
    for r in range(depth + 1):
        v = top - r
        K, I = compute(h, v, {(g, (-1) ** (r % 2))})
        for (a, y, sg, t), U in K.items():
            if a != g or sg != (-1) ** (r % 2):
                continue
            key = r, t
            pivots[key] = {k: (z, {}) for k, (z, _) in I[a, y, sg, t].items()}
            for x in U:
                if reducecol(pivots[key], x.copy(), {len(basis[key]): 1}):
                    basis[key].append(x.copy())

    def expand(r, t, i, kind):
        if not r and kind != S:
            return {}
        r2 = r - int(kind != S)
        t2 = t + (1 - kind if kind <= 2 else (-1 if kind == S else 1))
        sg = (-1) ** ((r2 + t2) % 2)
        op = (
            (lambda w: [(1, multiply(w, kind))])
            if kind <= 2
            else lambda w: act(kind, w)
        )
        y = apply(basis[r, t][i], op, sg)
        out = {}
        assert not reducecol(pivots.get((r2, t2), {}), y, out)
        return {j: -c % p for j, c in out.items()}

    matrices = {}
    for (r, t), L in basis.items():
        for i in range(len(L)):
            for kind in [0, 1, 2, S, V]:
                for j, c in expand(r, t, i, kind).items():
                    r2 = r - int(kind != S)
                    t2 = t + (1 - kind if kind <= 2 else (-1 if kind == S else 1))
                    matrices.setdefault((r2, t2, j, kind), {})[(r, t, i)] = (
                        c if kind <= 2 else -c
                    ) % p

    def actdual(w, kind):
        out = {}
        for (r, t, i), c in w.items():
            add(out, matrices.get((r, t, i, kind), {}), c)
        return out

    W = {(0, 0, 0): {(0, 0, 0): 1}}
    for r in range(depth + 1):
        for a in range(r + 1):
            for b in range(r + 1 - a):
                c = r - a - b
                if not r:
                    continue
                for j, u in enumerate((a, b, c)):
                    if not u:
                        continue
                    k = [a, b, c]
                    k[j] -= 1
                    y = actdual(W[tuple(k)], j)
                    if (a, b, c) in W:
                        assert W[a, b, c] == y
                    W[a, b, c] = y
    P = defaultdict(dict)
    for (a, b, c), w in W.items():
        r = a + b + c
        t = c - a
        assert reducecol(P[r, t], w.copy())
        y = {}
        if a:
            add(y, W[a - 1, b + 1, c], -a)
        if b:
            add(y, W[a, b - 1, c + 1], -2 * b)
        assert actdual(w, S) == y
        if r < depth:
            y = {}
            add(y, W[a + 1, b, c], 4 * (a + 2) + 2 * (b + 1) - 4 * (c + 1))
            if c:
                add(y, W[a, b + 2, c - 1], c)
            assert actdual(w, V) == y
    assert all(len(P[key]) == len(L) for key, L in basis.items())
    print(
        "cyclic module",
        h,
        g,
        top,
        "dimensions",
        *(
            sum(len(L) for (i, t), L in basis.items() if i == r)
            for r in range(depth + 1)
        ),
    )


# The character suffices to bound the possible pole range before constructing any cochains.
dims = lru_cache(None)(dims)


def character(h, M, d=17):
    D = dims()
    # d is ordinary degree. The shear-ideal grading g is shifted to
    # g+17-d in the matrix worker, which uses ordinary degree 17.
    pos = defaultdict(list)
    for g in range(-3 * h, 6 - 2 * h):
        G = g + 17 - d
        K = 2 * M - 16 - G
        for s, b in product(range(2), repeat=2):
            k = K - s - b
            e = 16 + G + s + b
            if k < 0 or e < 0:
                continue
            for (i, m, x, z), dim in D[e].items():
                if i != k:
                    continue
                t = 5 - x // 2 - s + b
                v = 5 + 3 * t + 3 * s - 2 * b - z
                if v > 2 * h - 3:
                    continue
                sg = (-1) ** ((15 - v - M) % 2)
                pos[v].append((g, sg, t, K, m, dim))
    return pos


def modules(remaining, d=17, limit=5):
    combined = defaultdict(set)
    setup = {}
    for h, M in sorted(remaining):
        pos = character(h, M, d)
        setup[h, M] = pos
        for v, items in pos.items():
            for g, sg, *_ in items:
                if g <= limit:
                    combined[h, v].add((g, sg))
    groups = {k: singular(*k, keep) for k, keep in combined.items()}
    rows = []
    tags = []
    D = dims()
    for (h, M), pos in setup.items():
        for v, items in pos.items():
            for (g, _, sg, lo, hi), mult in groups.get((h, v), {}).items():
                G = g + 17 - d
                K = 2 * M - 16 - G
                N = sum(
                    dim
                    for a, x, t, k, m, dim in items
                    if a == g and x == sg and lo <= t <= hi
                )
                if not N:
                    continue
                ms = set()
                for t in range(lo, hi + 1):
                    for s, b, dr in product((0, 1), (0, 1), (-1, 0, 1)):
                        e = 16 + G - dr + s + b
                        k = K + dr - s - b
                        if k < 0:
                            continue
                        x = 10 - 2 * t - 2 * s + 2 * b
                        z = 5 - v + 3 * t + 3 * s - 2 * b
                        for m in range(13):
                            if D[e].get((k, m, x, z)):
                                ms.add(m)
                bottom, top = min(ms), max(ms)
                assert top - bottom <= 5 and M - bottom + 1 <= 10
                R = min(N, 320)
                rows.append((0, G, v, lo, hi, K, bottom, top, N, R, R))
                tags.append((h, M, g, mult))
    return rows, tags


def evaluate(folder, rows):
    (folder / "tests").write_text(
        "".join(" ".join(map(str, row)) + "\n" for row in rows)
    )
    result = run(
        [str(folder / "slice")], cwd=folder, text=True, capture_output=True, check=False
    )
    if result.returncode:
        raise RuntimeError(result.stderr)
    lines = result.stdout.splitlines()
    assert len(lines) == len(rows)
    for row, line in zip(rows, lines):
        vals = tuple(map(int, line.split()))
        assert vals[1] == row[8] and sum(vals[-2:]) <= vals[1]
        yield vals


def coverage(h, M, g, top, depth):
    # All character matches in the three adjacent degrees, including their
    # full coefficient multiplicities. The depth is measured from top.
    counts = Counter()
    lengths = set()
    visited = set()
    for d in (16, 17, 18):
        for v, items in character(h, M, d).items():
            r = top - v
            for G, sg, t, K, m, dim in items:
                if g != G:
                    continue
                assert sg == (-1) ** (r % 2)
                if r < 0 or r > depth:
                    if v not in visited:
                        assert not singular(h, v, {(g, sg)})
                    visited.add(v)
                    continue
                # In Sym^r on the dual normals a weight-t basis has one
                # element for each A+B+C=r, C-A=t.
                n = max(0, 1 + (r - abs(t)) // 2)
                if not n:
                    continue
                counts[d] += dim * n
                lengths.add(m - r)
    lo, hi = min(lengths), max(lengths)
    assert hi - lo <= 4 and M - lo + 1 <= 8
    return (2, g, top, 0, 0, 2 * M - 16 - g, lo, hi, counts[17], 512, 512), tuple(
        counts[d] for d in (16, 17, 18)
    )


def neighbors(folder):
    # At d=18 the excess is <=18 for h=2. At most five positive
    # exterior letters have cost one; each additional one costs >=3.
    for d, weights, limit in [
        (18, [9], 0),
        (18, range(10, 14), 1),
        (16, range(9), 1),
    ]:
        rows, tags = modules({(2, M) for M in weights}, d, limit)
        sides = Counter()
        rest = Counter()
        for (h, M, g, w), (n0, n1, n2, a, b) in zip(tags, evaluate(folder, rows)):
            sides[M, g] += w * n1
            if n1 > a + b:
                rest[M, g] += w * (n1 - a - b)
        print(
            "adjacent",
            d,
            "blocks",
            len(rows),
            "middle",
            sorted(sides.items()),
            "bounds",
            sorted(rest.items()),
        )
        assert rest == ({(8, -2): 5} if d == 16 else {})


def transport_replay(folder, remaining):
    print("surviving positive coefficient sectors", sorted(remaining))
    rows, tags = modules(remaining)
    potential = Counter()
    for (h, M, g, mult), (n0, n1, n2, a, b) in zip(tags, evaluate(folder, rows)):
        if n1 > a + b:
            potential[h, M, g] += mult * (n1 - a - b)
    print("coefficient strings", len(rows), "bounds", sorted(potential.items()))
    assert potential == {(1, 10, 2): 3, (2, 9, 1): 1}
    classes(1, 2, -5, 5)
    classes(2, 1, -6, 1)
    # Full scalar matrices with the verified shifted coefficient modules.
    shifted, counts = zip(coverage(1, 10, 2, -5, 5), coverage(2, 9, 1, -6, 1))
    rest = 0
    for h, (n0, n1, n2, a, b) in enumerate(evaluate(folder, shifted), 1):
        assert (n0, n1, n2) == counts[h - 1]
        print("transport", h, n0, n1, n2, a, b, n1 - a - b)
        assert n1 - a - b == h - 1
        rest += n1 - a - b
    neighbors(folder)
    return rest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        sectors, old = nonlinear(folder, run_replay(folder))
        more = transport_replay(folder, sectors)
        print("mixed upper bound", old + more)
