"""Two independent charge tests on path graphs via reversed chart Hermite signatures."""

from itertools import combinations, product
from flint import fmpq as Q, fmpq_mat as M
from collections import Counter
from functools import lru_cache
import json
from importlib import import_module
import sys
from math import gcd, isqrt
import sympy as sp

z = import_module("2026-12-13-z5-extension")
u = import_module("2026-12-13-z5-nonincident")
m = z.m
d = m.base.BULK
u.routes.update(
    {
        r["index"]: r["route"]
        for r in json.loads((d / "path_bare.json").read_bytes())["rows"]
    }
)
m.routes.update(u.routes)
slots = {
    181: [17, 23, 42, 43, 44, 47],
    182: [15, 16, 17, 21, 22, 23, 30, 31, 32, 39, 40, 41, 45, 46],
}
z.e.u.SLOTS.update(slots)


def read(i):
    return json.loads((d / f"current_{i}.json").read_bytes())


keys = ("1", "z3", "z5", "z3*z3", "z7")


def coeff(v, n=5):
    assert set(v) <= set(keys[:n])
    return [Q(str(v.get(k, 0))) for k in keys[:n]]


def make():
    a, b = read(181), read(182)
    K = M([coeff(v["bare"]) for v in [a, b]])
    assert M([list(t[:2]) for t in K.tolist()]).det()
    out = []
    for n in (1, 2):
        G = (
            M(K.tolist()[:n] + [[int(i == j) for j in range(5)] for i in range(n, 5)])
            .inv()
            .tolist()
        )
        T = M([r[n:] for r in G])
        A = [(M([coeff(t) for t in v]) * T).tolist() for v in b["currents"]]
        D = M([[t for r in e for t in r] for e in A])
        B, r = D.transpose().rref()
        assert r == [8, 5][n - 1]
        out.append((A, M(B.tolist()[:r]).transpose().tolist()))
    return out


def space(X):
    H, r = M(X).rref()
    return tuple(tuple(y) for y in H.tolist()[:r])


def repres(X, labels):
    a = []
    for i in labels:
        if M([X[j] for j in a + [i]]).rank() > len(a):
            a.append(i)
    return a


@lru_cache(None)
def grid(n):
    v = [(a, k - a) for k in range(n + 1) for a in range(k + 1)]
    C = M([[u**a * w**b for a, b in v] for u, w in v])
    return v, C.inv()


def evals(A):
    n = len(A[0][0])
    nodes, H = grid(n)
    N = []
    for u, v in nodes:
        B = [(M([[u, v, 1 - 2 * u - 3 * v]]) * M(q)).tolist()[0] for q in A]
        N.append([M(list(x)).det() for x in combinations(B, n)])
    return (H * M(N)).transpose().tolist()


def roots(B):
    d = len(B[0][0])
    v, _ = grid(d)
    m = d * (d + 1) // 2
    D = evals(B)
    U = M([r[m:] for r in D])
    assert U.det()
    V = (-U.inv() * M([r[:m] for r in D])).tolist()
    C = [[int(i == j) for j in range(m)] for i in range(m)] + V
    X, Y = [M([C[v.index((a + t, b + 1 - t))] for a, b in v[:m]]) for t in range(2)]
    assert X * Y == Y * X
    f = (X + 2 * Y).charpoly()
    assert f.degree() == m
    z = [Q(m)]
    for k in range(1, 2 * m - 1):
        z.append(
            -sum(f[m - a] * z[k - a] for a in range(1, min(m, k - 1) + 1))
            - (k * f[m - k] if k <= m else 0)
        )
    mat = M([[z[i + j] for i in range(m)] for j in range(m)])
    sig = 0
    for n in range(m):
        p = mat[n, n]
        assert p
        sig += 1 if p > 0 else -1
        for i in range(n + 1, m):
            for j in range(n + 1, m):
                mat[i, j] -= mat[i, n] * mat[n, j] / p
    return sig


def graph():
    (Y, A), (W, B) = make()
    counts = Counter()
    reps = {}
    for I in combinations(range(16), 5):
        R = space([B[j] for j in I])
        n = len(R)
        counts[n] += 1
        if n == 5:
            R = space([A[j] for j in I])
            assert len(R) == 5
        if n >= 4:
            reps.setdefault(R, I)
    assert list(sorted(counts.items())) == [(2, 8), (3, 482), (4, 2611), (5, 1267)]
    assert M(evals([Y[j] for j in [0, 1, 3, 4, 7, 12]])).det()
    reference = json.loads((d / "pair_path.json").read_bytes())["five"]
    expected = {tuple(t["labels"]): t["real"] for t in reference["classes"]}
    hist = Counter()
    for r, I in reps.items():
        E, H = (Y, A) if len(r) == 5 else (W, B)
        T = repres(H, I)
        k = roots([E[j] for j in T])
        assert k == expected[I] > 0
        hist[len(r), k] += 1
    assert len(hist) == 7
    both = []
    for n in range(6, 17):
        k = Counter()
        for I in combinations(range(16), n):
            if padded(181, I) and padded(182, I):
                k[M([B[j] for j in I]).rank()] += 1
        both.append([n, k[3], k[4], k[5]])
    assert both[:3] == [[6, 7, 0, 0], [7, 18, 99, 0], [8, 8, 272, 551]]
    return dict(
        ranks=sorted(counts.items()),
        padded=both,
        real=sorted([d, k, n] for (d, k), n in hist.items()),
    )


def tensor(i, first, extra=None):
    chart, planes = first
    data = read(i)
    for j, e, b, a in zip(
        slots[i], data["integrals"], chart["slots"], planes, strict=True
    ):
        assert j == e["slot"] == b["slot"] == a["slot"]
        assert e["scalar_sha256"] == b["digest"] and e["plane_sha256"] == a["digest"]
        assert e["channels"] == a["euler"]["channels"]
    E = list(map(tuple, m.base.DATA[i]["edges"]))
    equations = []
    for k in range(12):
        for s in range(3):
            equations.append(
                [int(j == s) * ((a == k) - (b == k)) for a, b in E for j in range(3)]
                + [int(k == 11) - int(k == 8 + s)]
            )
    aut = list(m.symmetries(E))
    assert len(aut) == data["automorphisms"]
    for p in aut:
        for h, (a, b) in enumerate(E):
            j = E.index(tuple(sorted([p[a], p[b]])))
            for s in range(3):
                row = [0] * 49
                row[3 * h + s] = 1
                for x, c in ((8 + s, -1), (11, 1)):
                    if p[x] != 11:
                        row[3 * j + p[x] - 8] += c * (1 if p[a] < p[b] else -1)
                equations.append(row)
    assert M(equations).rank() == data["rank"]
    if extra is not None:
        assert E[15] == (10, 11)
        equations.append([0] * 47 + [8, -3])
    D = M(equations)
    U = M([coeff(a) for e in data["currents"] for a in e] + [coeff(data["bare"])])
    assert not (D * U).rank()
    piv = [48, *slots[i]]
    assert M(equations + [[int(k == j) for k in range(49)] for j in piv]).rank() == 49
    assert U.tolist()[48] == coeff(
        next(
            r["channels"]
            for r in json.loads((d / "path_bare.json").read_bytes())["rows"]
            if r["index"] == i
        )
    )
    assert M([U.tolist()[j] for j in slots[i]]) == M(
        [coeff(e["channels"]) for e in data["integrals"]]
    )
    bounds = m.path.bounds()
    signs = Counter()
    for j, v in enumerate(U.tolist()[:-1]):
        lo, hi = [
            sum(h(x * y for y in bounds[a]) for x, a in zip(v, keys))
            for h in (min, max)
        ]
        assert lo * hi > 0 or lo == hi == 0
        signs["+" if lo > 0 else "-" if hi < 0 else "zero"] += 1
    return dict(chart=chart, planes=planes, signs=signs)


def witnesses():
    admin = json.loads((d / "directions181.json").read_bytes())
    w = dict((tuple(t), p) for t, p in admin["primes"])
    w.update(
        {
            tuple(t): c
            for t, c in json.loads((d / "directions181_conics.json").read_bytes())
        }
    )
    return w


def local(A, c):
    if isinstance(c, int):
        assert sp.isprime(c)
        if c == 2:
            assert all(
                sum(a * x for a, x in zip(A, v)) % 16
                for v in product((0, 1, 4, 9), repeat=3)
                if any(x % 2 for x in v)
            )
        else:
            h = next(i for i, r in enumerate(A) if r % c == 0)
            a, b, e = A[h], A[h - 1], A[h - 2]
            assert a % c == 0 and sp.legendre_symbol(-b * e, c) == -1
        return False
    if c[0] == "Y":
        _, v = c
        assert any(v) and sum(a * x * x for a, x in zip(A, v)) == 0
        return True
    _, i, f, g = c
    assert all(x > 0 and a % (x * x) == 0 for x, a in zip(g, A))
    a, b, e = [A[j] // g[j] ** 2 for j in (i, i - 1, i - 2)]
    assert (
        f > 1
        and f % 2
        and not a % f
        and gcd(f, a // f) == 1
        and sp.jacobi_symbol(-b * e, f) == -1
    )
    return False


def primitive(x):
    a = [int(t.p) * int(t.q) for t in x]
    while True:
        w = gcd(*a)
        a = [x // w for x in a]
        for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            w = gcd(a[i], a[j])
            if w > 1:
                a[i] //= w
                a[j] //= w
                a[k] *= w
                break
        else:
            return a


def classify(rows, key, w, stat):
    if len(rows) < 3 or M([r[3:] for r in rows]).rank() != 3:
        return (0, 0, 0, 0)
    if M([[r[j] for j in (0, 1, 3)] for r in rows]).rank() != 3:
        return (1, 0, 0, 0)
    piv = [next(i for i, v in enumerate(r) if v) for r in rows]
    free = [i for i in range(6) if i not in piv]
    G = M(6, len(free))
    for j, p in enumerate(free):
        G[p, j] = 1
        for i, r in zip(piv, rows):
            G[i, j] = -r[p]
    assert not (M(rows) * G).rank()
    if not any(G[2, j] for j in range(len(free))):
        return (1, 1, 1, 1)
    h = next(j for j in range(len(free)) if G[2, j])
    D = M(6, 6)
    for i, j, t in [(0, 4, 1), (1, 5, 1), (2, 3, -1)]:
        D[i, j] = D[j, i] = t
    v = G.transpose().tolist()
    base = [x / v[h][2] for x in v[h]]
    y = M(
        [base]
        + [[x - r[2] * z for x, z in zip(r, base)] for j, r in enumerate(v) if j != h]
    )
    F = y * D * y.transpose()
    diag = []
    for k in range(F.nrows() - 1, 0, -1):
        if F[k, k] == 0:
            if any(F[j, k] for j in range(k)):
                return (1, 0, 0, 0)
            continue
        diag.append(F[k, k])
        col = M([[F[j, k]] for j in range(F.nrows())])
        F -= col * col.transpose() / F[k, k]
    a = F[0, 0]
    if not a:
        return (1, 0, 0, 0)
    if not diag:
        return (1, 1, 1, 1)
    if all(v * a > 0 for v in diag):
        return (1, 0, 1, 1)
    for v in diag:
        b = -a / v
        if b >= 0 and isqrt(int(b.p) * int(b.q)) ** 2 == b.p * b.q:
            return (1, 0, 0, 0)
    if len(diag) == 1:
        return (1, 0, 0, 1)
    c = w.pop(key)
    stat["prime" if isinstance(c, int) else c[0]] += 1
    A = primitive([a] + diag)
    if isinstance(c, int):
        for i in range(3):
            while not A[i] % (c * c):
                A[i] //= c * c
        A = primitive(list(map(Q, A)))
    return (1, 0, 0, int(not local(A, c)))


def padded(i, I):
    E = m.base.DATA[i]["edges"]
    e = [
        [int(a == r) - int(b == r) for r in range(12)]
        for j, (a, b) in enumerate(E)
        if j not in I
    ]
    if len(I) == 16:
        return True
    X = M(e).rank()
    return (
        M(e + [[int(k == j) for k in range(12)] for j in range(8, 12)]).rank() == X + 4
    )


def conics():
    f = read(181)
    W = M([[1, 0, 0], [0, 1, 1], [0, 1, -1]])
    A = [W * M([coeff(v, 3) for v in e]) for e in f["currents"]]
    inv = M([coeff(f["bare"], 3)] + A[0].tolist()[:2]).inv()
    U = []
    for T in A:
        a, b, t = (T * inv).tolist()
        assert not a[2] and not b[1] and b[2] == a[1]
        U.append([a[0], b[0], t[0], a[1], t[1], t[2]])
    counts = []
    admin = json.loads((d / "directions181.json").read_bytes())
    w = witnesses()
    classes = {}
    stat = Counter()
    for n in range(3, 17):
        sums = [0] * 5
        for I in combinations(range(16), n):
            R = space([U[j] for j in I])
            if R not in classes:
                classes[R] = classify(R, I, w, stat)
            T = classes[R]
            sums = [a + b for a, b in zip(sums, (*T, T[0] and padded(181, I)))]
        counts.append([n, *sums])
    assert classes[space([U[j] for j in (0, 1, 3, 4, 7, 12)])][1]
    assert classes[space([U[j] for j in (0, 1, 3, 7, 12)])][3]
    assert counts == admin["counts"] and not w
    return dict(support=counts, classes=len(classes), ternary=stat)


def run(root):
    f = root / "htf181"
    q = root / "htf182"
    h = root / "htfsq182"
    if "--reuse" in sys.argv:
        left = z.reuse(f, slots[181])
        right = z.reuse(q, slots[182])
        chart, values = z.reuse(h, ["00"])
    else:
        bank = m.base.calibrate()

        def one(folder, i):
            return u.verify_scalar(folder, i, slots), [
                u.verify_one(folder, j, bank) for j in slots[i]
            ]

        left = one(f, 181)
        right = one(q, 182)
        saved = m.inverse
        try:
            z.e.d.selected = lambda i: ["00"]
            m.inverse = lambda i, t, selected: z.e.d.inverse(i, t)
            chart = u.verify_scalar(h, 182, {182: ["00"]})
            values = [u.verify_one(h, "00", bank)]
        finally:
            m.inverse = saved
    return dict(
        first=tensor(181, left),
        second=z.finish(182, right, (chart, values[0])),
        counts=conics(),
        paired=graph(),
    )


if __name__ == "__main__":
    print(json.dumps(run(z.Archive(sys.argv[1])), indent=1))
