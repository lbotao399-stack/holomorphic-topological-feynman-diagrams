"""Exact scalar checks, original edge selections and exceptional fields on 73, 75 and 96."""

from importlib import import_module
from itertools import combinations, product
from collections import Counter
from flint import fmpq_mat as Matrix, fmpq as Q, fmpq_poly as Poly, fmpz_poly
from math import lcm
from pathlib import Path
import json, sys

g = import_module("2026-12-13-z5-general")
m = g.m
slots = {
    73: (18, 19, 20, 21, 22, 23, 36, 37, 38, 39, 40, 41, 45, 46),
    75: (18, 19, 20, 21, 22, 23, 36, 37, 38, 42, 43, 44, 45, 46),
    96: (18, 19, 20, 21, 22, 23, 30, 31, 32, 42, 43, 44, 45, 46),
}


def two_columns(rows):
    return [
        [Poly([u, v]) for u, v in zip(g.coords([a]), g.coords([b]))] for a, b in rows
    ]


def quad(rows):
    # At the first charge zero, only the first two entries remain.
    d = Poly([])
    top = False
    for u, v in combinations(rows, 2):
        f = m.cofactor([u[:2], v[:2]]).to_dict()
        p = Poly([f.get((0, i, 2 - i), Q(0)) for i in range(3)])
        top |= p.degree() == 2
        d = d.gcd(p)
    return top and d.degree() == 0


def single(i, discs):
    (Y,) = g.pencil(g.load(i))
    p, q = next((r, s) for a, b, r, s in Y if r)
    assert [i for i, row in enumerate(Y) if row[2]] == list(range(10, 16))
    assert all(not (r * q - s * p) and not (r - m.s * r(1, 0, 0)) for a, b, r, s in Y)
    Y = [row[:3] for row in Y]
    counts, bases, _ = m.flats(Y)
    direct = Counter()
    rational = Counter()
    distinct = {}
    labels = {}
    n = 0
    for key, N in counts.items():
        S = bases[key]
        if len(S) < 3:
            continue
        h = next((j for j in S if Y[j][2]), None)
        if h is None:
            continue
        u = Y[h][2](1, 0, 0)
        L = [
            [Y[j][v] * u - Y[h][v] * Y[j][2](1, 0, 0) for v in (0, 1)]
            for j in S
            if j != h
        ]
        if len(S) == 3:
            # A rational row combination with independent restrictions has a
            # rational zero off the plane.
            def det(k):
                a, b = [L[0][j] + k * L[1][j] for j in (0, 1)]
                return a(0, 1, 0) * b(0, 0, 1) - a(0, 0, 1) * b(0, 1, 0)

            assert any(det(v) for v in (0, 1, 2))
            continue
        assert quad([Y[j] for j in S])
        rational.update(N)
        W = two_columns(L)
        if len(S) == 5:
            # Independent of direction precisely when every binary combination
            # has full rank.
            assert (
                Matrix([m.cofactor(t).coeffs() for t in combinations(W, 3)]).rank() == 4
            )
            direct.update(N)
            continue
        f = m.cofactor(W)
        assert f.degree() == 3
        hkey = m.member([g.coords(z) for z in L])
        if hkey not in distinct:
            den = lcm(*(int(x.q) for x in f))
            num = fmpz_poly([int(den * c) for c in f])
            disc = int(num.discriminant())
            discs.append(disc)
            distinct[hkey] = dict(
                bases=[],
                real=3 if disc > 0 else 1,
                coefficients=list(map(str, num)),
                checks=g.classify(num),
            )
            labels[hkey] = f / f[3]
        assert labels[hkey] == f / f[3]
        distinct[hkey]["bases"].append([S, g.table(N)])
        n += 1
    assert n == 25 and len(distinct) == 14
    return dict(
        index=i,
        always=g.table(direct),
        rational=g.table(rational),
        orbits=list(distinct.values()),
    )


def previous(discs):
    # Rebuild the defining discriminants from the previously checked
    # representatives for the simultaneous product.
    first = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    for graph in first["graphs"]:
        r = graph["rank"]
        for x in [r["intrinsic"], *r["exceptions"]]:
            q = Q(x)
            discs.append(int(q.p * q.q))
    a, b, c = map(Q, first["joint"]["extra_quadratic"])
    q = b * b - 4 * a * c
    discs.append(int(q.p * q.q))
    data = json.loads(Path(g.__file__).with_suffix(".json").read_bytes())["directions"]
    A, B = g.load(127), g.load(117)
    (Y,) = g.pencil(A)

    def add(rec, X):
        p, q = g.isolate(X)
        assert rec["sha256"] == m.digest([list(map(str, h)) for h in (p, q)])
        discs.append(int(p.discriminant()))

    add(data["intrinsic"], [Y[i] for i in data["intrinsic"]["edges"]])
    Y = m.system(B)
    for r in data["single"]["orbits"]:
        add(r, [Y[i] for i in r["edges"]])
    Y = g.pencil(A, B)
    for r in data["joint"]["orbits"]:
        add(r, [z[i] for i in r["edges"] for z in Y])


def ninety_six(discs):
    (Y,) = g.pencil(g.load(96))
    counts, bases, _ = m.flats(Y)
    S = next(v for v in bases.values() if len(v) == 5)
    X = [Y[i] for i in S]
    assert any(
        g.full([[v[j] for j in ij] for v in X]) == 10
        for ij in combinations(range(4), 3)
    )
    f, w = g.isolate(X)
    assert g.sturm(f) == 10
    U, V = Poly([0, 1]), w
    ded = []
    for block in combinations(X, 4):
        poly = m.cofactor(block)

        def derivative(du, dv):
            values = Poly([])
            for k, c in poly.terms():
                i, j = map(int, k[1:])
                if i >= du and j >= dv:
                    values += c * (i if du else j) * U ** (i - du) * V ** (j - dv)
            return values % Poly(f)

        ded.append([derivative(a, 1 - a)[j] for a in range(2) for j in range(10)])
    assert Matrix(ded).rank() == 5
    discs.append(int(f.discriminant()))
    return dict(
        basis=S,
        checks=g.classify(f),
        real=10,
        polynomial=list(map(str, f)),
        second=list(map(str, w)),
        always=g.table(next(N for k, N in counts.items() if len(k) == 5)),
    )


def joint(docs):
    A = g.pencil(*docs)
    n = len(docs)
    if n == 2:
        assert all(not (p - m.s * p(1, 0, 0)) for z in A for row in z for p in row[1:])

        def wins(S):
            rows = [g.coords(z[j]) for j in S for z in A]

            def rank(*indices):
                return Matrix([[z[j] for j in indices] for z in rows]).rank()

            dimension = rank(0, 1, 2, 3, 6)
            if dimension == 5:
                return True
            assert not (
                rank(1, 2) == 2 and rank(3, 6) == 2 and rank(1, 2, 3, 6) < dimension
            )
            return False

    else:

        def wins(S):
            X = two_columns([z[j] for j in S for z in A])
            p = Poly([])
            top = False
            for T in combinations(X, 3):
                f = m.cofactor(T)
                top |= f.degree() == 3
                p = p.gcd(f)
                if top and p.degree() == 0:
                    return True
            assert not top or p.roots()
            return False

    slots = range(16)
    small = []
    good = []
    padding = []
    rejected = {0}
    for k in range(1, 17):
        active = set()
        for S in combinations(slots, k):
            code = sum(1 << j for j in S)
            if all((code ^ (1 << j)) in rejected for j in S):
                if not wins(S):
                    active.add(code)
                    continue
                small.append(S)
            good.append(S)
            if all(g.separate(d["index"], S) for d in docs):
                padding.append(S)
        rejected = active

    def data(groups):
        return dict(
            counts=g.table(Counter(map(len, groups))),
            first=groups[:1],
            digest=m.digest(groups),
        )

    return dict(minimal=data(small), all=data(good), padding=data(padding))


def analyze():
    discs = []
    singletons = [single(i, discs) for i in (73, 75)]
    d96 = ninety_six(discs)
    previous(discs)
    assert len(discs) == 142
    primes = g.products(discs)
    docs = [g.load(i) for i in slots]
    return dict(
        singles=singletons,
        third=d96,
        paired=joint(docs[:2]),
        triple=joint(docs),
        primes=primes,
    )


from flint import fmpz_mat as Z


def eight():
    cases = (96, 127, 117, 129, 150, 73, 75)
    active = set(combinations(range(16), 8))
    out = []
    for i in cases:
        E = m.base.DATA[i]["edges"]
        B = [[int(a == v) - int(b == v) for v in range(8)] for a, b in E]
        G = Z(B)
        count = int((G.transpose() * G).det())
        active = {J for J in active if Z([B[j] for j in J]).det()}
        labels = sorted(tuple(j for j in range(16) if j not in J) for J in active)
        out.append(
            dict(
                index=i,
                count=count,
                common=len(labels),
                first=labels[:1],
                sha256=m.digest(labels),
            )
        )
    assert out[1]["common"] == 840
    return out


def binary(entry):
    # Construct the primitive matrices directly from first currents,
    # checking the polynomial bases in the binary multiplication argument.
    doc = g.load(entry["index"])
    K = g.vector(doc["bare"])
    assert not K[3] and not K[4]
    E = []
    for j in entry["basis"]:
        row = g.primitive(
            [
                K[0] * v[k] - K[k] * v[0]
                for v in map(g.vector, doc["currents"][j])
                for k in (1, 2, 4, 3)
            ]
        )
        E.append(row)
    assert all(not any(r[2::4] + r[3::4]) for r in E[:4]) and E[4][2]
    A = Matrix([r[0::4] for r in E[:4]])
    B = Matrix([r[1::4] for r in E[:4]])
    L = Matrix(entry["L"])
    U, V = (L * A).tolist(), (L * B).tolist()
    assert L.det() and U[:3] == V[1:] and not any(U[3] + V[0])
    T = Matrix(U[:3])
    a, b, c = g.primitive(T.inv().tolist()[0])
    assert entry["functional"] == [a, b, c] and a * c > b * b
    p, r = entry["ratio"]
    assert E[4][2] * p == E[4][3] * r
    return dict(index=entry["index"], determinant=a * c - b * b)


def extras():
    data = json.loads((m.base.BULK / "z5_mixed.json").read_bytes())
    return dict(eight=eight(), binary=list(map(binary, data[:2])))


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
    if i == 73:
        dip[47] = 8
    else:
        dip[46], dip[47] = 8, -8
    dip[48] = -3
    rows.append(dip)
    assert Matrix(rows) * Z == Matrix(len(rows), 5)
    rows.extend([[int(j == k) for j in range(49)] for k in [48, *slots[i]]])
    assert Matrix(rows).rank() == 49
    assert Z.rank() == 4 + (i == 96)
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


def compose(rows):
    return dict(graphs=rows, directions=analyze(), controls=extras())


if __name__ == "__main__":
    bank = m.base.calibrate()
    rows = []
    for i, f in zip(slots, map(Path, sys.argv[1:]), strict=True):
        chart = m.verify_scalar(f, i, slots[i])
        parts = [m.verify_one(f, j, bank) for j in slots[i]]
        rows.append(assemble(i, chart, parts))
    print(json.dumps(compose(rows), indent=1))
