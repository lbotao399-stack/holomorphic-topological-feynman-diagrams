"""Determinant-cube comparison for positive E8 jets and the two primary fields."""

import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from characters import denominator, parts, trace

PRIME = 1009
TOP = (5, 5, 5)


def sign(s):
    return (-1) ** sum(i > j for i, j in combinations(s, 2))


PERMS = tuple((s, sign(s)) for s in permutations(range(3)))


# Pack the three GL(3) weights, the excess k and the number of T's in
# five-bit digits. Weight 15 suffices; the largest Weyl-shifted entry is 7.
def key(i, j, l, k, t=0):
    return i + (j << 5) + (l << 10) + (k << 15) + (t << 20)


def boxes(p):
    return (p & 31) + ((p >> 5) & 31) + ((p >> 10) & 31)


def excess(p):
    return (p >> 15) & 31


HIGH = key(24, 24, 24, 0)
V = Counter(
    key(*(int(i in subset) for i in range(3)), r - 1, int(r == 3))
    for r in range(1, 4)
    for subset in combinations(range(3), r)
)


def multiply(a, b):
    out = Counter()
    pools = [[] for _ in range(16)]
    for q, y in b.items():
        for j in range(16 - boxes(q)):
            pools[j].append((q, y))
    for p, x in a.items():
        for q, y in pools[boxes(p)]:
            if ((p + q) & HIGH) == 0:
                out[p + q] += x * y
    return out


def twist(a, n):
    """Adams operation including the permutation sign of each odd letter."""
    return Counter(
        {
            n * p: x * (-1) ** ((n - 1) * excess(p))
            for p, x in a.items()
            if n * boxes(p) <= 15 and (n * p & HIGH) == 0
        }
    )


def integral(a):
    assert all(x >= 0 and F(x).denominator == 1 for x in a.values())
    return Counter({p: int(x) for p, x in a.items() if x})


def gauge():
    """Cycle-index averaging of the invariant E8 colour character."""
    out = Counter()
    twists = {m: twist(V, m) for m in range(1, 16)}
    for n in range(16):
        for partition in parts(n):
            factor = F(trace(partition), denominator(partition))
            if factor:
                t = Counter({0: 1})
                for m in partition:
                    t = multiply(t, twists[m])
                for p, x in t.items():
                    out[p] += x * factor
    return integral(out)


def lie():
    """Mobius inversion of PBW. Higher Adams indices have no retained weight."""
    t = Counter()
    for n, mu in [(1, 1), (2, -1), (3, -1), (5, -1), (6, 1), (7, -1)]:
        u = Counter({0: 1})
        w = twist(V, n)
        for d in range(1, 15 // n + 1):
            u = multiply(u, w)
            for p, x in u.items():
                t[p] += F(mu * x, d * n)
    return integral(t)


def symmetric(l, n):
    """Graded symmetric powers by Newton recurrence."""
    h = [Counter({0: 1})]
    psi = {}
    for m in range(1, n + 1):
        psi[m] = twist(l, m)
        t = Counter()
        for d in range(1, m + 1):
            t.update(multiply(h[m - d], psi[d]))
        assert all(x % m == 0 and x >= 0 for x in t.values())
        h.append(Counter({p: x // m for p, x in t.items() if x}))
    return h


def cyclic(h, q):
    t = Counter()
    for r in h[q:]:
        t.update(r)
    t.subtract(multiply(V, t))
    return integral(t)


def highest(poly, shape, k=0, t=0):
    x = 0
    for s, sgn in PERMS:
        r = tuple(shape[i] - i + s[i] for i in range(3))
        if min(r) >= 0:
            x += sgn * poly[key(*r, k, t)]
    assert x >= 0
    return x


def counts():
    c = gauge()
    h = symmetric(lie(), 15)
    c2, c8 = cyclic(h, 2), cyclic(h, 8)
    forests = symmetric(c2, 7)
    f = Counter()
    for p in forests:
        f.update(p)
    octics = [multiply(c8, p) for p in forests[:4]]
    out = {}
    shapes = 0
    for i in range(6):
        for j in range(i + 1):
            for l in range(j + 1):
                shape = i, j, l
                shapes += 1
                total, metric, octic, other = [], [], [], []
                for k in range(j + l + 1):
                    cs = fs = os = 0
                    for t in range(k // 2 + 1):
                        a = highest(c, shape, k, t)
                        b = highest(f, shape, k, t)
                        d = [highest(p, shape, k, t) for p in octics]
                        assert a - b - sum(d) == int(shape == TOP and k == 0)
                        if any(d):
                            out["".join(map(str, (*shape, k, t)))] = d
                        cs += a
                        fs += b
                        os += sum(d)
                    total.append(cs)
                    metric.append(fs)
                    octic.append(os)
                    other.append(cs - fs - os)
                if any(octic):
                    print(
                        shape,
                        "E8",
                        total,
                        "metric",
                        metric,
                        "octic",
                        octic,
                        "other",
                        other,
                    )
    assert shapes == 56
    print(shapes, "shapes verified, including all excesses and triple-jet counts")
    return out


@cache
def assignments(spec, v, labels):
    """Highest vector at fixed odd polarization. Matrices 1..3=X, 4..8=U, 9=T."""
    i, j, l, k, t = map(int, spec)
    n = i + j + l - k
    u = k - 2 * t
    assert len(labels) == u and set(labels) <= {1, 2, 3}
    pairs = j - l - v
    triples = j - k + t - pairs
    assert min(pairs, triples, v) >= 0 and v <= u
    terms = []
    blocks = [tuple(permutations(range(1, h + 1))) for h in [2] * pairs + [3] * triples]
    for p in permutations(range(u)):
        if any(labels[r] != 3 for r in p[:v]):
            continue
        core = [9] * t + [1] * (i - j) + [4 + r for r in p] + [labels[r] for r in p[v:]]
        for choices in product(*blocks):
            a = core + [r for b in choices for r in b]
            assert len(a) == n
            sgn = sign(p)
            for b in choices:
                sgn *= sign(b)
            terms.append(a + [sgn])
    assert 0 < len(terms) <= 7776
    return np.asarray(terms, dtype=np.int32)


def terms(spec, labels, desc):
    """Collect symmetric octic arguments and canonicalize the final bracket."""
    v, layout, perm = desc
    a = assignments(spec, v, tuple(labels))
    assert sorted(perm) == list(range(a.shape[1] - 1))
    assert len(layout) in [8, 9, 10] and 1 <= min(layout) <= max(layout) <= 8
    assert sum(layout) == len(perm) and min(layout[8:], default=2) >= 2
    w = a[:, perm].copy()
    signs = a[:, -1].copy()
    start = 0
    ar = np.zeros((a.shape[0], 10), dtype=np.uint32)
    for r, q in enumerate(layout):
        e = start + q
        if q >= 2:
            x, y = w[:, e - 2].copy(), w[:, e - 1].copy()
            # A two-argument metric is symmetric, a bracket is antisymmetric.
            if r < 8 or q > 2:
                signs *= np.sign(y - x)
            w[:, e - 2] = np.minimum(x, y)
            w[:, e - 1] = np.maximum(x, y)
        ar[:, r] = w[:, start:e] @ np.array([16**z for z in range(q)], dtype=np.int64)
        start = e
    ar[:, :8].sort(axis=1)
    if len(layout) == 10:
        ar[:, 8:].sort(axis=1)
    vec, rev = np.unique(ar.view("V40").ravel(), return_inverse=True)
    coeff = np.zeros(len(vec), dtype=np.int32)
    np.add.at(coeff, rev, signs)
    return vec[coeff != 0].view(np.uint32).reshape(-1, 10), coeff[coeff != 0]


def det(a):
    """Determinant modulo the prime, with row swaps."""
    a = np.array(a, dtype=np.int64) % PRIME
    d = 1
    for i in range(len(a)):
        k = next((k for k in range(i, len(a)) if a[k, i]), None)
        if k is None:
            return 0
        if i != k:
            a[[k, i]] = a[[i, k]]
            d = -d
        x = int(a[i, i])
        d = d * x % PRIME
        a[i] = a[i] * pow(x, -1, PRIME) % PRIME
        a[i + 1 :] = (a[i + 1 :] - a[i + 1 :, i, None] * a[i]) % PRIME
    return d


def direct(desc, spec, labels):
    """Uncollected first probe. Use all subsets instead of the signed Gray code."""
    x = 23
    mats = []
    for _ in range(9):
        z = []
        for _ in range(64):
            x = (1664525 * x + 1013904223) % (1 << 32)
            z.append((x >> 8) % PRIME)
        mats.append(np.array(z, dtype=np.int64).reshape(8, 8))

    @cache
    def word(args):
        if len(args) == 1:
            return mats[args[0] - 1]
        a, b = mats[args[0] - 1], word(args[1:])
        return (a @ b - b @ a) % PRIME

    @cache
    def mixed(roots):
        # Compute all column minors for each initial set of rows by the determinant recurrence.
        masks = np.array(list(product((0, 1), repeat=8)), dtype=np.int64)
        a = (masks @ np.array([word(r) for r in roots]).reshape(8, 64)).reshape(
            -1, 8, 8
        )
        table = {0: 1}
        for j in range(8):
            for cols in combinations(range(8), j + 1):
                mask = sum(1 << c for c in cols)
                table[mask] = (
                    sum(
                        (-1) ** (i + j) * a[:, j, c] * table[mask ^ (1 << c)]
                        for i, c in enumerate(cols)
                    )
                    % PRIME
                )
        return int(128 * ((-1) ** masks.sum(1) @ table[255]) % PRIME)

    v, layout, perm = desc
    value = 0
    for row in assignments(spec, v, tuple(labels)):
        start = 0
        roots = []
        z = int(row[-1])
        for q in layout:
            r = tuple(int(row[i]) for i in perm[start : start + q])
            start += q
            if len(roots) < 8:
                roots.append(r)
            else:
                z = z * int(np.trace(word(r[:1]) @ word(r[1:]))) % PRIME
        if z and all(np.any(word(r)) for r in roots):
            value += z * mixed(tuple(sorted(roots)))
    return value % PRIME


def minors(expected):
    probes = json.loads((HERE / "octic.json").read_text())
    assert probes.keys() == expected.keys()
    payload = []
    samples = {"44410", "55310", "55550", "55551", "55552"}
    for spec, (labels, cols) in probes.items():
        assert [sum(len(d[1]) == 8 + b for d in cols) for b in range(4)] == expected[
            spec
        ]
        for desc in cols:
            keys, coeff = terms(spec, labels, desc)
            assert 0 < len(keys) <= 7776
            payload.append(f"{len(cols)} {len(keys)}")
            payload.extend(
                " ".join(map(str, [c, *w])) for c, w in zip(coeff, keys, strict=True)
            )
    with TemporaryDirectory() as path:
        exe = Path(path) / "octic"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", HERE / "octic.cpp", "-o", exe], check=True
        )
        output = subprocess.check_output(
            [exe], input="\n".join(payload) + "\n", text=True
        )
    lines = iter(output.splitlines())
    total = 0
    for spec, (labels, cols) in probes.items():
        a = [list(map(int, next(lines).split())) for _ in cols]
        assert all(len(r) == len(cols) for r in a)
        d = det(a)
        assert d != 0
        if spec in samples:
            assert direct(cols[-1], spec, labels) == a[-1][0] != 0
        print(spec, "size", len(cols), "det mod", PRIME, d)
        total += len(cols)
    assert next(lines, None) is None and total == 282
    print(
        len(probes), "nonzero minors,", total, "columns,", len(samples), "direct checks"
    )


def monomials(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield i, j, n - i - j


def closed(r, length):
    """Transposed closed jets (r), (r,1) and (r,1,1)."""
    g = Counter()
    for p in monomials(r):
        g[key(*p, r - length)] += 1
    for p in monomials(r + 1):
        g[key(*p, r + 1 - length)] += sum(x > 0 for x in p) - 1
    for p in monomials(r - 1):
        g[key(*(1 + x for x in p), r + 2 - length)] += 1
    return +g


def integrated():
    two = symmetric(closed(2, 2), 7)
    four = symmetric(closed(4, 3), 3)
    koszul = [Counter(key(*p, 0) for p in monomials(h)) for h in range(6)]
    sizes = {}
    for s, r in enumerate(two):
        for t, m in enumerate(four):
            if s % 2 or 2 * s + 4 * t > 15:
                continue
            poly = multiply(r, m)
            dims = [
                highest(multiply(poly, a), TOP, 15 - 2 * s - 3 * t - h)
                if 2 * s + 4 * t + h <= 15
                else 0
                for h, a in enumerate(koszul)
            ]
            c = sum((-1) ** h * x for h, x in enumerate(dims))
            print("R,M", s, t, "exterior counts", dims, "integrated", c)
            if c:
                sizes[s, t] = c
    assert sizes == {(0, 3): 1, (2, 2): 2, (4, 1): 1}


def maps():
    e = sp.eye(5)
    X, Y, Z = e.col(1), e.col(0), e.col(0) - e.col(1)
    q, r = e.row(0), e.row(1)
    s = -q - r
    assert X.dot(q) == Y.dot(r) == Z.dot(s) == 0
    assert X.dot(r) * Y.dot(s) * Z.dot(q) == -1
    # M^3 differential. Two pairings independently detect the two columns.
    p = [e.row(i) for i in range(4)]
    pot = [e.row(i) for i in (1, 2, 4, 4)]

    def vol(i, j, a):
        return sp.Matrix.vstack(p[i], pot[i], p[j], pot[j], a).det()

    def columns(i, j, U, W, d):
        a, b = U.dot(p[i]), U.dot(p[j])
        c, f = W.dot(p[i]), W.dot(p[j])
        return d * (a * c + b * f), d * (a * f + b * c)

    # R1=e^1 wedge e^4, R2=e^2 wedge e^3 at momenta e^1, e^2.
    q = e.row(4)
    r = -q - p[0] - p[1]
    d = sp.Matrix.vstack(p[0], e.row(3), p[1], e.row(2), q).det()
    assert d == 1
    U = e.col(0)
    for i in range(2):
        W = e.col(i) - e.col(4)
        assert U.dot(q) == W.dot(r) == 0
        assert columns(0, 1, U, W, d) == (1 - i, i)
        assert U.dot(r) * W.dot(q) == 1
    # R^2 M^2 differential, every pair of the four R's included once.
    W = e.col(0) - e.col(1)
    assert W.dot(-sum(p, sp.zeros(1, 5))) == 0
    rows = []
    for i, j in combinations(range(4), 2):
        a, b = [h for h in range(4) if h not in (i, j)]
        U = sp.Matrix([vol(i, j, e.row(h)) for h in range(5)])
        q = p[i] + p[j]
        assert U.dot(q) == 0
        rows.append(columns(a, b, U, W, vol(a, b, q)))
    assert rows == [(0, 0), (0, 1), (0, 0), (0, 0), (-1, 0), (0, 0)]
    print(
        "cubic column up to scale",
        (1, 1),
        "next map",
        rows,
        "sum",
        tuple(map(sum, zip(*rows))),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    minors(counts())
    integrated()
    maps()
