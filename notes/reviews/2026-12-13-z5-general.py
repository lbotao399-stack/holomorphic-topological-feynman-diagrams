"""Direct inverse charts, Euler replay and exceptional fields on the two double-star graphs."""

from importlib import import_module
from itertools import combinations, product
from pathlib import Path
from collections import Counter
import json, sys
import sympy as sp
from flint import fmpq_mat as Matrix, fmpq as Q, fmpz_poly, fmpq_poly, nmod_poly
from math import gcd, lcm

m = import_module("2026-12-13-z5-first")
slots = {
    127: (15, 16, 17, 21, 22, 23, 33, 34, 35, 42, 43, 44, 45, 46),
    117: (15, 16, 17, 21, 22, 23, 33, 34, 35, 39, 40, 41, 45, 46),
}
channels = ["1", "z3", "z5", "z3*z3", "z7"]


def load(i):
    return json.loads((m.base.BULK / f"current_{i}.json").read_bytes())


def vector(a):
    assert set(a) <= set(channels)
    return [Q(a.get(k, "0")) for k in channels]


# Each column is a linear function of the first three charges.
def pencil(*docs):
    r = len(docs)
    bare = Matrix([vector(d["bare"]) for d in docs])
    A = Matrix([r0[:r] for r0 in bare.tolist()]).inv() * Matrix(
        [r0[r:] for r0 in bare.tolist()]
    )

    def trim(v):
        row = vector(v)
        return (Matrix([row[r:]]) - Matrix([row[:r]]) * A).tolist()[0]

    def el(e):
        return [
            sum(a * x for a, x in zip(t, (m.s, m.x, m.y)))
            for t in zip(*(trim(v) for v in e))
        ]

    return [[el(e) for e in d["currents"]] for d in docs]


# At infinity the maximal minors span all binary forms. In the affine
# chart require the reduced basis to be v-g(u), f(u) of the expected degree.
def isolate(Y):
    r = len(Y[0])
    assert len(Y) == r + 1
    det = [m.cofactor(W) for W in combinations(Y, r)]
    anti = Matrix(
        [[p.to_dict().get((0, i, r - i), Q(0)) for i in range(r + 1)] for p in det]
    )
    assert anti.det()
    u, v = sp.symbols("u v")
    G = list(
        sp.groebner(
            [m.index_polynomial(p, u, v) for p in det], v, u, order="lex", domain=sp.QQ
        )
    )
    n = r * (r + 1) // 2
    assert (
        len(G) == 2
        and sp.degree(G[0], v) == 1
        and G[0].coeff(v) == 1
        and not G[1].has(v)
        and sp.degree(G[1], u) == n
    )
    p = sp.Poly(G[1], u, domain=sp.QQ)
    f = fmpz_poly([int(t) for t in p.clear_denoms()[1].all_coeffs()[::-1]])
    w = fmpq_poly(
        [Q(str(t)) for t in sp.Poly(v - G[0], u, domain=sp.QQ).all_coeffs()[::-1]]
    )
    assert gcd(*map(int, f)) == 1 and f.leading_coefficient() > 0
    return f, w


def classify(f):
    checks = []
    n = f.degree()
    tags = set()
    for p in sp.primerange(3, 2000):
        r = nmod_poly([int(c % p) for c in f], p)
        if r.degree() != n:
            continue
        factors = r.factor()[1]
        if any(e > 1 for _, e in factors):
            continue
        d = sorted(a.degree() for a, _ in factors)
        found = set()
        if d == [n]:
            found.add("all")
        if d == [1, n - 1]:
            found.add("long")
        if [j for j in d if not j % 2] == [2]:
            found.add("two")
        if found - tags:
            checks.append((p, d))
            tags |= found
            if len(tags) == 3:
                return checks
    raise ArithmeticError((tags, f.degree(), [k.degree() for k, n in f.factor()[1]]))


def sturm(f):
    terms = [fmpq_poly(f), fmpq_poly(f.derivative())]
    while terms[-1].degree():
        terms.append(-(terms[-2] % terms[-1]))

    def changes(sign):
        s = [int(x.leading_coefficient() * sign ** x.degree() > 0) for x in terms]
        return sum(a != b for a, b in zip(s, s[1:]))

    return changes(-1) - changes(1)


def coords(v):
    return tuple(
        a.to_dict().get(e, Q(0)) for a in v for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    )


# Include both readings at a label or skip both. Gather subsets by row space.
def spaces(A, B):
    rows = {(): [Counter({0: 1}), (), ()]}
    Y = A + B
    for i in range(16):
        for k, (v, J, S) in [(k, (c.copy(), q, t)) for k, (c, q, t) in rows.items()]:
            h = k
            for j in (i, i + 16):
                h2 = m.member([*h, coords(Y[j])])
                if h2 != h:
                    J = J + (j,)
                h = h2
            rows.setdefault(h, [Counter(), J, S + (i,)])[0].update(
                {j + 1: n for j, n in v.items()}
            )
    assert sum(sum(v.values()) for v, q, s in rows.values()) == 2**16
    return Y, rows


def full(X):
    exps = [(i, j, 3 - i - j) for i in range(4) for j in range(4 - i)]
    return Matrix(
        [
            [d.to_dict().get(e, Q(0)) for e in exps]
            for d in (m.cofactor(t) for t in combinations(X, 3))
        ]
    ).rank()


def separate(i, S):
    z = list(range(12))
    for j, (a, b) in enumerate(m.base.DATA[i]["edges"]):
        if j in S:
            continue
        z = [z[a] if t == z[b] else t for t in z]
    return len(set(z[-4:])) == 4


def padded():
    answer = []
    for j in range(17):
        S = [
            I
            for I in combinations(range(16), j)
            if all(separate(i, I) for i in (117, 127))
        ]
        answer.append(len(S))
        if len(answer) == 7:
            first = min(S)
    return dict(counts=answer, first=first)


# Independent Legendre signs form a square matrix over the two-element field.
def products(discs):
    rows = {}
    for p in sp.primerange(1500, 10000):
        if any(d % p == 0 for d in discs):
            continue
        line = sum(
            1 << i for i, v in enumerate(discs) if pow(v, (p - 1) // 2, p) == p - 1
        )
        while line and line.bit_length() in rows:
            line ^= rows[line.bit_length()][0]
        if line:
            rows[line.bit_length()] = [line, p]
        if len(rows) == len(discs):
            return [v[1] for v in rows.values()]
    raise ValueError(len(rows))


def table(C):
    return [C[n] for n in range(17)]


def analysis():
    discs = []

    def orbit(X, edges, counts):
        f, g = isolate(X)
        discs.append(int(f.discriminant()))
        return dict(
            edges=edges,
            counts=table(counts),
            primes=classify(f),
            real=sturm(f),
            sha256=m.digest([list(map(str, h)) for h in (f, g)]),
        )

    d1, d2 = load(127), load(117)
    (Y,) = pencil(d1)
    counts, bases, _ = m.flats(Y)
    J = next(v for v in bases.values() if len(v) == 5)
    X = [Y[i] for i in J]
    assert any(
        full([[v[j] for j in ij] for v in X]) == 10 for ij in combinations(range(4), 3)
    )
    intrinsic = orbit(X, J, next(v for k, v in counts.items() if len(k) == 5))
    assert (
        all(not vector(v)[3] for row in d2["currents"] for v in row)
        and not vector(d2["bare"])[3]
    )
    # For 117 alone use the same balanced basis as 129 and 150.
    YY = m.system(d2)
    counts, bases, _ = m.flats(YY)
    assert full([YY[i] for i in next(v for v in bases.values() if len(v) == 5)]) == 10
    solo = []
    always = Counter()
    real = Counter()
    solvable = Counter()
    for k, nums in counts.items():
        J = bases[k]
        if len(k) == 4:
            rec = orbit([YY[i] for i in J], J, nums)
            solo.append(rec)
            solvable.update(nums)
            if not rec["real"]:
                real.update(nums)
        if len(k) == 5:
            always.update(nums)
            real.update(nums)
            solvable.update(nums)
    single = dict(
        always=table(always),
        real=table(real),
        rank_at_least_four=table(solvable),
        orbits=solo,
    )
    both = []
    always = Counter()
    solvable = Counter()
    Y, rows = spaces(*pencil(d1, d2))
    rank3 = []
    for k, (nums, J, S) in rows.items():
        X = [Y[i] for i in J]
        assert len(k) == len(J)
        if len(k) == 3:
            f = m.cofactor(X)
            w = next(t for t in ((0, -1, 1), (0, 0, -1)) if not f(*t))
            rank3.append(dict(indices=S, direction=w, counts=table(nums)))
        if len(k) == 4:
            rec = orbit(X, S, nums)
            assert rec["real"]
            both.append(rec)
            solvable.update(nums)
        if len(k) >= 5:
            assert full(X) == 10
            always.update(nums)
            solvable.update(nums)
    assert all(always[i] == sp.binomial(16, i) for i in range(6, 17))
    joint = dict(
        always=table(always),
        solvable=table(solvable),
        rank3=rank3,
        orbits=both,
        padding=padded(),
    )
    assert len(discs) == 96
    assert len(solo) == 26 and len(both) == 69
    return dict(intrinsic=intrinsic, single=single, joint=joint, primes=products(discs))


def system(i, d):
    edges = list(map(tuple, m.base.DATA[i]["edges"]))
    assert len(list(m.symmetries(edges))) == d["automorphisms"] == 1
    rows = []
    for x, j in product(range(12), range(3)):
        rows.append(
            [int(j == a) * ((u == x) - (v == x)) for u, v in edges for a in range(3)]
            + [(x == 11) - (x == 8 + j)]
        )
    assert Matrix(rows).rank() == d["rank"] == 33
    dip = [0] * 49
    if i == 127:
        dip[46], dip[47] = 8, -8
    else:
        dip[47] = 8
    dip[48] = -3
    rows.append(dip)
    answers = Matrix(
        [vector(v) for row in d["currents"] for v in row] + [vector(d["bare"])]
    )
    assert Matrix(rows) * answers == Matrix(len(rows), 5)
    which = [j["slot"] for j in d["integrals"]]
    assert which == list(slots[i])
    rows.extend([[int(j == k) for j in range(49)] for k in [48, *which]])
    assert Matrix(rows).rank() == 49
    assert answers.rank() == (5 if i == 127 else 4)
    ref = next(
        v
        for v in json.loads((m.base.BULK / "path_bare.json").read_bytes())["rows"]
        if v["index"] == i
    )
    assert ref["channels"] == d["bare"]
    for v in d["integrals"]:
        assert answers.tolist()[v["slot"]] == vector(v["channels"])
    bounds = m.path.bounds()

    def sign(a):
        if not any(a):
            return 0
        z = [[q * w for w in bounds[k]] for q, k in zip(a, channels, strict=True)]
        lo, hi = [sum(map(op, z)) for op in (min, max)]
        assert lo * hi > 0
        return 1 if lo > 0 else -1

    signs = [sign(row) for row in answers.tolist()[:-1]]
    assert signs == d["checks"]["signs"]
    return dict(rank=answers.rank(), signs=[signs.count(v) for v in (1, -1, 0)])


def assemble(i, chart, parts):
    d = load(i)
    assert chart["index"] == d["index"] == i
    for v, r, z in zip(d["integrals"], chart["slots"], parts, strict=True):
        assert v["slot"] == z["slot"] == r["slot"]
        assert v["scalar_sha256"] == r["digest"] and v["plane_sha256"] == z["digest"]
        assert v["channels"] == z["euler"]["channels"]
    return dict(chart=chart, planes=parts, tensor=system(i, d))


def primitive(row):
    D = lcm(*(int(a.q) for a in row))
    Z = [int(a * D) for a in row]
    c = gcd(*Z)
    return [v // c for v in Z]


def rational(index, entry):
    doc = load(index)
    n = 3 + int(index == 127)
    order = [1, 2, 4, 3][:n]
    K = vector(doc["bare"])
    Y = []
    for i in entry["basis"]:
        nums = primitive(
            [
                v[j] * K[0] - v[0] * K[j]
                for v in map(vector, doc["currents"][i])
                for j in order
            ]
        )
        Y.append(
            [sum(r * x for r, x in zip(nums[j::n], (m.s, m.x, m.y))) for j in range(n)]
        )
    H = entry["rational"]["weights"]
    B = [
        [sum(k * r[j] for k, r in zip(h, Y, strict=True)) for j in range(n)] for h in H
    ]
    f = m.cofactor(B)
    coef = f.to_dict()
    content = gcd(*(int(c) for c in coef.values()))
    assert content and all(c.q == 1 for c in coef.values())
    f = f // content
    p = 17 if n == 3 else 19
    singular = []
    for I in product(range(p), repeat=3):
        if I == (0, 0, 0):
            continue
        v = int(f(*I))
        if v % p == 0:
            assert v % (p * p) and all(
                (int(f(*(x + p * (k == j) for k, x in enumerate(I)))) - v) % (p * p)
                == 0
                for j in range(3)
            )
            singular.append(I)

    assert len(singular) == (0 if n == 3 else 18 * len(entry["rational"]["singular"]))
    if n == 4:
        q, g = isolate(Y)
        assert list(map(int, q)) == entry["exceptional"]["polynomial"]
        assert list(map(str, g)) == entry["exceptional"]["c_of_b"]
        U, V = fmpq_poly([0, 1]), g
        ded = []
        for block in combinations(Y, 4):
            poly = m.cofactor(block)

            def derivative(du, dv):
                values = fmpq_poly([])
                for k, c in poly.terms():
                    i, j = map(int, k[1:])
                    if i >= du and j >= dv:
                        values += c * (i if du else j) * U ** (i - du) * V ** (j - dv)
                return values % fmpq_poly(q)

            ded.append([derivative(a, 1 - a)[j] for a in range(2) for j in range(10)])
        assert Matrix(ded).rank() == 5
    return dict(
        index=index,
        p=p,
        singular_classes=len(singular) // (p - 1),
        digest=m.digest(sorted([list(map(int, k)), str(v)] for k, v in f.terms())),
    )


def local():
    return [
        rational(entry["index"], entry)
        for entry in json.loads((m.base.BULK / "z5_general.json").read_bytes())
    ]


def compose(rows):
    return dict(graphs=rows, directions=analysis(), combinations=local())


if __name__ == "__main__":
    bank = m.base.calibrate()
    rows = []
    for i, f in zip(slots, map(Path, sys.argv[1:]), strict=True):
        chart = m.verify_scalar(f, i, slots[i])
        parts = [m.verify_one(f, j, bank) for j in slots[i]]
        rows.append(assemble(i, chart, parts))
    print(json.dumps(compose(rows), indent=1))
