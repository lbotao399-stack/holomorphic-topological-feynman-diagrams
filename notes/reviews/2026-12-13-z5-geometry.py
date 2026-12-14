"""Dual controls for two first-order degree-ten defects, and the real obstruction."""

from importlib import import_module
from itertools import combinations, product
from pathlib import Path
from collections import Counter
from flint import fmpq_mat as Matrix, fmpq as Q, nmod_poly, nmod_mat
import json, sys

g = import_module("2026-12-13-z5-general")
m = g.m
slots = {
    i: (18, 19, 20, 21, 22, 23, 30, 31, 32, w, w + 1, w + 2, 45, 46)
    for i, w in ((82, 42), (90, 39), (74, 42), (69, 39), (70, 42), (71, 36))
}


def tensor(i, d):
    E = m.base.DATA[i]["edges"]
    assert len(list(m.symmetries(E))) == d["automorphisms"] == 1
    Z = Matrix([g.vector(v) for e in d["currents"] for v in e] + [g.vector(d["bare"])])
    rows = []
    for x, j in product(range(12), range(3)):
        rows.append(
            [int(a == j) * ((u == x) - (v == x)) for u, v in E for a in range(3)]
            + [(x == 11) - (x == 8 + j)]
        )
    assert Matrix(rows).rank() == d["rank"] == 33
    dip = [0] * 49
    if i in (90, 69, 71):
        dip[47] = 8
    else:
        dip[46], dip[47] = 8, -8
    dip[48] = -3
    rows.append(dip)
    assert Matrix(rows) * Z == Matrix(len(rows), 5)
    rows.extend([[int(j == k) for j in range(49)] for k in [48, *slots[i]]])
    assert Matrix(rows).rank() == 49
    assert Z.rank() in (4, 5)
    bare = next(
        r["channels"]
        for r in json.loads((m.base.BULK / "path_bare.json").read_bytes())["rows"]
        if r["index"] == i
    )
    assert d["bare"] == bare
    for v in d["integrals"]:
        assert Z.tolist()[v["slot"]] == g.vector(v["channels"])
    bounds = m.path.bounds()

    def sign(a):
        if not any(a):
            return 0
        z = [[q * w for w in bounds[k]] for q, k in zip(a, g.channels, strict=True)]
        lo, hi = [sum(map(op, z)) for op in (min, max)]
        assert lo * hi > 0
        return 1 if lo > 0 else -1

    signs = [sign(row) for row in Z.tolist()[:-1]]
    assert signs == d["checks"]["signs"]
    return dict(rank=Z.rank(), signs=[signs.count(v) for v in (1, -1, 0)])


def assemble(i, chart, parts):
    d = g.load(i)
    assert chart["index"] == d["index"] == i
    for j, v, r, z in zip(slots[i], d["integrals"], chart["slots"], parts, strict=True):
        assert j == v["slot"] == z["slot"] == r["slot"]
        assert v["scalar_sha256"] == r["digest"] and v["plane_sha256"] == z["digest"]
        assert v["channels"] == z["euler"]["channels"]
    return dict(chart=chart, planes=parts, tensor=tensor(i, d))


def obstruction(X, f, h):
    # Rational point and two other distinct roots over the residue field.
    p = 31
    F = nmod_poly([int(t % p) for t in f], p)
    assert F.degree() == 10 and F.gcd(F.derivative()).degree() == 0

    def red(v):
        return (int(v.p) * pow(int(v.q), -1, p)) % p

    H = nmod_poly([red(c) for c in h], p)
    R = sorted((int(a), int(H(a))) for a, n in F.roots())
    assert len(R) == 3 and R[0] == (0, 30)
    minors = [m.cofactor(T) for T in combinations(X, 4)]
    A = []
    for x, y in R:

        def ev(P):
            return (
                sum(
                    red(c) * pow(x, int(i), p) * pow(y, int(j), p)
                    for (_, i, j), c in P.terms()
                )
                % p
            )

        assert not any(ev(v) for v in minors)
        for j in (1, 2):
            A.append([ev(v.derivative(j)) for v in minors])
    assert nmod_mat(A, p).rank() == 5 and nmod_mat(A[:2], p).rank() == 2
    return dict(prime=p, points=R, jets=A)


def degree_ten(i, discs):
    (Y,) = g.pencil(g.load(i))
    counts, bases, _ = m.flats(Y)
    S = next(v for v in bases.values() if len(v) == 5)
    # Use the second source coordinate as affine denominator.
    X = [
        [p(0, 1, 0) * m.s + p(1, 0, 0) * m.x + p(0, 0, 1) * m.y for p in Y[j]]
        for j in S
    ]
    assert any(
        g.full([[v[j] for j in k] for v in X]) == 10 for k in combinations(range(4), 3)
    )
    f, h = g.isolate(X)
    data = dict(basis=S, digest=m.digest([list(map(str, t)) for t in (f, h)]))
    if i == 82:
        assert not f[0] and h[0] == -1
        data["rational"] = [0, 1, -1]
        data["obstruction"] = obstruction(X, f, h)
        k = list(f)[1:]
    else:
        k = list(f)
        V = g.fmpq_poly(f)
        U = g.fmpq_poly([0, 1])

        def derivative(P, j):
            d = (
                sum(
                    (
                        c * U ** int(u) * h ** int(v)
                        for (_, u, v), c in P.derivative(j).terms()
                    ),
                    g.fmpq_poly([]),
                )
                % V
            )
            return [d[b] for b in range(10)]

        J = Matrix(
            [
                derivative(p, 1) + derivative(p, 2)
                for p in (m.cofactor(t) for t in combinations(X, 4))
            ]
        )
        assert J.rank() == 5
        data["jet_rank"] = J.rank()
    q = g.fmpz_poly(list(k))
    data["real_irrational"] = g.sturm(q)
    data["primes"] = g.classify(q)
    data["degree"] = q.degree()
    discs.append(int(q.discriminant()))
    return data


def combined(discs):
    X, T = g.spaces(*g.pencil(g.load(82), g.load(90)))
    counts = Counter(map(len, T))
    low = []
    always = Counter()
    rational = Counter()
    tags = []
    successful = set()
    for k, (n, J, S) in T.items():
        Y = [X[j] for j in J]
        if len(k) == 3:
            p = m.cofactor(Y)
            root = next(t for t in ((0, -1, 1), (0, 0, 1)) if not p(*t))
            low.append(dict(indices=S, direction=root, counts=g.table(n)))
        if len(k) == 4:
            f, h = g.isolate(Y)
            real = g.sturm(f)
            assert real > 0
            tags.append(
                dict(
                    indices=S,
                    digest=m.digest([list(map(str, t)) for t in (f, h)]),
                    primes=g.classify(f),
                    real=real,
                    counts=g.table(n),
                )
            )
            discs.append(int(f.discriminant()))
            rational.update(n)
        if len(k) >= 5:
            assert g.full(Y) == 10
            successful.add(k)
            always.update(n)
            rational.update(n)
    pads = []
    for j in range(17):
        C = []
        for S in combinations(range(16), j):
            if all(g.separate(i, S) for i in (82, 90)):
                if len(S) < 6:
                    H = m.member([g.coords(X[z]) for i in S for z in (i, 16 + i)])
                    if H not in successful:
                        continue
                C.append(S)
        pads.append(len(C))
        if C and sum(pads) == len(C):
            first = C[0]
    assert all(always[j] == g.sp.binomial(16, j) for j in range(6, 17))
    return dict(
        counts=g.table(counts),
        low=low,
        orbits=tags,
        always=g.table(always),
        rational=g.table(rational),
        padded=pads,
        first=first,
    )


def analyze():
    discs = []
    cases = [degree_ten(i, discs) for i in [82, 90]]
    both = combined(discs)
    assert len(discs) == 77
    return dict(cases=cases, both=both, primes=g.products(discs))


if __name__ == "__main__":
    bank = m.base.calibrate()
    out = []
    for i, f in zip((82, 90), map(Path, sys.argv[1:]), strict=True):
        chart = m.verify_scalar(f, i, slots[i])
        parts = [m.verify_one(f, j, bank) for j in slots[i]]
        out.append(assemble(i, chart, parts))
    print(json.dumps(dict(graphs=out, directions=analyze()), indent=1))
