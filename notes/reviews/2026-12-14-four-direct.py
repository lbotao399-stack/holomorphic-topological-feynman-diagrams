"""Homogeneous multiplication on all successful rational triples of four direct paths."""

from flint import fmpq, fmpq_mpoly_ctx, nmod_poly, nmod_mat, fmpq_mat
from math import gcd, lcm, isqrt
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
from functools import cache
from flint import fmpz_mat as I, fmpz_poly as Z
from math import factorial

ctx = fmpq_mpoly_ctx.get(("x", "y", "z"))
x, y, z = ctx.gens()
keys = ("1", "z3", "z5", "z3*z3", "z7")
base = Path(__file__).resolve().parents[2] / "explore/circuit-general/bulk3-angular"
graphs = (81, 87, 112, 169)


@cache
def data(i):
    d = json.loads((base / f"current_{i}.json").read_text())
    block = [
        [[fmpq(str(v.get(k, 0))) for k in keys] for v in arm] for arm in d["currents"]
    ]
    r = fmpq_mat([v[3:] for row in block for v in row]).rank()
    s = fmpq_mat([[v[k] for v in row] for k in [3, 4] for row in block]).rank()
    assert r == s == 1
    return block, r


def columns(i, slots):
    W, r = data(i)
    return [
        [
            (
                sum(t * w for t, w in zip((x, y, z), v[:3]))
                if k == 0
                else ctx.constant(v[k + 2])
            )
            for row in [W[j] for j in slots]
            for v in row
        ]
        for k in range(3)
    ], r


def det(u, v, w):
    return sum(u[i] * (v[i - 2] * w[i - 1] - v[i - 1] * w[i - 2]) for i in range(3))


def system(slots):
    rows = []
    for i in graphs:
        (L, U, V), r = columns(i, slots)

        def d(q):
            return [q[i::3] for i in range(3)]

        l = d(L)

        def derivative(H):
            h = d(H)
            return sum(det(*(l[:i] + [h[i]] + l[i + 1 :])) for i in range(3))

        rows.append((det(*l), derivative(U), derivative(V)))

    return rows


def equations(slots):
    rows = system(slots)
    high = [a if a else b for l, a, b in rows]
    assert sum(bool(a) for a in high) >= 3
    if all(high):
        forms = [det(*a) for a in combinations(rows, 3)]
    else:
        active = [row for row, h in zip(rows, high) if h]
        lone = [row[0] for row, h in zip(rows, high) if not h]
        forms = [det(*active), lone[0]]
    return [primitive(v) for v in forms], [primitive(h) for h in high if h]


def powers(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


def primitive(f):
    D = f.to_dict()
    a = lcm(*(int(v.q) for v in D.values()))
    d = {k: int(v * a) for k, v in D.items()}
    b = gcd(*d.values())
    return {k: c // b for k, c in d.items()}


def quotient(gens, n, p):
    basis = powers(n)
    j = {m: i for i, m in enumerate(basis)}
    rows = []
    for f in gens:
        terms = [(m, c % p) for m, c in f.items()]
        for k in powers(n - sum(terms[0][0])):
            row = [0] * len(j)
            for m, c in terms:
                row[j[tuple(a + b for a, b in zip(k, m))]] = c
            rows.append(row)
    R, r = nmod_mat(rows, p).rref()
    piv = {}
    for row in R.tolist()[:r]:
        piv[next(i for i, t in enumerate(row) if t)] = row
    f = [i for i in range(len(j)) if i not in piv]
    nf = {
        k: [-int(piv[i][y]) if i in piv else int(i == y) for y in f]
        for k, i in j.items()
    }
    return [basis[t] for t in f], nf


def probe(g, high, p):
    B, _ = quotient(g, 8, p)
    C, R = quotient(g, 9, p)
    n = 33 if len(g) == 4 else 21
    if len(B) != n or len(C) != n:
        return

    def lift(i):
        return nmod_mat(
            [R[tuple(k + int(j == i) for j, k in enumerate(v))] for v in B], p
        )

    T = lift(1)
    if T.rank() != n:
        return
    T = T.inv()
    X, Z = lift(0) * T, lift(2) * T
    assert X * Z == Z * X

    T = nmod_mat([[int(i == j) for j in range(n)] for i in range(n)], p)
    M = [X * X, X, T, X * Z, Z, Z * Z]
    mats = []
    for h in high:
        H = 0 * T
        for m, v in zip(
            M, [(2, 0, 0), (1, 1, 0), (0, 2, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2)]
        ):
            H += m * (h.get(v, 0) % p)
        mats.append(H)
    if (
        nmod_mat(
            [r for L, R in combinations(mats, 2) for r in (L * R).tolist()], p
        ).rank()
        != n
    ):
        return
    f = X.charpoly()
    if f.gcd(f.derivative()).degree() > 0:
        return
    return f


def reconstruct(g, p):
    B, _ = quotient(g, 8, p)
    basis = powers(9)
    slot = {k: j for j, k in enumerate(basis)}
    cols = []
    for f in g:
        for t in powers(9 - sum(next(iter(f)))):
            a = [0] * 55
            for k, v in f.items():
                a[slot[tuple(x + y for x, y in zip(k, t))]] = v
            cols.append(a)
    R, n = nmod_mat([[v % p for v in a] for a in cols], p).transpose().rref()
    keep = [cols[next(i for i, v in enumerate(row) if v)] for row in R.tolist()[:n]]
    assert n + len(B) == 55
    lift = {}
    for i, j, k in basis:
        b = i
        while b and (b - 1, i + j - b, k) in B:
            b -= 1
        lift[slot[i, j, k]] = slot[b, i + j - b, k], i - b
    base = {r: i for i, r in enumerate(sorted(set(r for r, k in lift.values())))}
    assert len(base) == n
    labels = [
        [(base[lift[l][0]], lift[l][1], v) for l, v in enumerate(row) if v]
        for row in keep
    ]
    values = []
    for t in range(len(B) + 1):
        f = [[0] * n for _ in labels]
        for i, row in enumerate(labels):
            for j, d, w in row:
                f[i][j] += w * t**d
        values.append(I(f).det())
    out = Z()
    w = Z([1])
    for k in range(len(B) + 1):
        assert values[0] % factorial(k) == 0
        out += w * (values[0] // factorial(k))
        w *= Z([-k, 1])
        values = [b - a for a, b in zip(values, values[1:])]
    out //= out.content()
    return out if out.leading_coefficient() > 0 else -out


def digest(data):
    return sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def real_count(T):
    roots = T.complex_roots()
    assert len(roots) == T.degree() and all(n == 1 for r, n in roots)
    n = 0
    for r, _ in roots:
        mates = [z for z, m in roots if z.overlaps(r.conjugate())]
        assert len(mates) == 1
        n += mates[0] is r
    return n


def normalize(f, p):
    return nmod_poly([int(a % p) for a in f], p)


def record(f):
    assert f.leading_coefficient() > 0
    return dict(degree=f.degree(), real=real_count(f), digest=digest(list(map(str, f))))


def tests(labels):
    g, high = equations(labels)
    for p in [100003, 100019, 100043, 100049, 100057, 100069, 100103]:
        m = probe(g, high, p)
        if m is not None:
            break
    else:
        raise AssertionError(labels)
    T = reconstruct(g, p)
    L = normalize(T, p)
    assert L == m * L.leading_coefficient()
    assert T.degree() == 33 if len(g) == 4 else T.degree() == 21
    return T, p


def check_factor(T, row):
    assert all(row[k] == v for k, v in record(T).items())
    n = T.degree()
    tags = set()
    for p, pattern in row["cycles"]:
        t = normalize(T, p)
        assert t.degree() == n
        factors = t.factor()[1]
        assert all(k == 1 for w, k in factors)
        assert sorted(w.degree() for w, k in factors) == pattern
        if pattern == [n]:
            tags.add("all")
        if pattern == [1, n - 1]:
            tags.add("long")
        if [d for d in pattern if d % 2 == 0] == [2]:
            tags.add("pair")
    assert len(tags) == 3
    return [n, row["real"], row["digest"]]


def verify(labels, components, discs):
    T, p = tests(labels)
    assert len(components) in [1, 2]
    if len(components) > 1:
        fac = T.factor()[1]
        assert len(fac) == 2 and all(e == 1 for _, e in fac)
        rows = sorted(
            [f if f.leading_coefficient() > 0 else -f for f, e in fac],
            key=lambda f: f.degree(),
        )
        assert rows[0] * rows[1] == T
    else:
        rows = [T]
    out = []
    for f, row in zip(rows, sorted(components, key=lambda r: r["degree"]), strict=True):
        out.append(check_factor(f, row))
        if row["digest"] not in discs:
            discs[row["digest"]] = int(f.discriminant())
        if "sample" in row:
            P = normalize(f, 100003)
            assert [int(v / P.leading_coefficient()) for v in P.coeffs()] == row[
                "sample"
            ]
    return [labels, p, out]


def distinct():
    lines = []
    for i in graphs:
        block, r = data(i)
        lines.append(next(v[3:] for row in block for v in row if any(v[3:])))
    assert all(fmpq_mat([a, b]).rank() == 2 for a, b in combinations(lines, 2))


def rejected(doc):
    K = []
    supports = []
    for i in graphs:
        b = json.loads((base / f"current_{i}.json").read_bytes())["bare"]
        assert not any(b.get(k, 0) for k in keys[3:])
        K.append([fmpq(str(b.get(k, 0))) for k in keys[:3]])
        supports.append(
            {i for i, r in enumerate(data(i)[0]) if any(y for d in r for y in d[3:])}
        )

    def cross(a, b):
        return [a[j - 2] * b[j - 1] - a[j - 1] * b[j - 2] for j in range(3)]

    assert fmpq_mat(K).rank() == 3
    trials = (
        [[1, 2, 3]]
        + [cross(k, [2, 3, 5]) for k in K]
        + [cross(k, v) for k, v in combinations(K, 2)]
    )
    assert all(any(t) for t in trials)
    missing = [
        list(t)
        for t in combinations(range(16), 3)
        if any(h.isdisjoint(t) for h in supports)
    ]
    assert missing == doc["missing"]
    for labels, j in doc["rational"]:
        W = [[p(*trials[j]) for p in r] for r in system(labels)]
        assert fmpq_mat(W).rank() == fmpq_mat([r[1:] for r in W]).rank()
    return len(missing), len(doc["rational"])


def independence(primes, discs):
    assert len(primes) == len(discs)
    a = []
    for p in primes:
        assert all(p % i for i in range(2, isqrt(p) + 1))
        signs = [pow(d % p, (p - 1) // 2, p) for d in discs.values()]
        assert set(signs) <= {1, p - 1}
        a.append([int(t > 1) for t in signs])
    assert nmod_mat(a, 2).rank() == len(primes)
    return len(primes)


def low_tests():
    rows = []
    supports = []
    for i in graphs:
        doc = json.loads((base / f"current_{i}.json").read_bytes())
        K = [fmpq(str(doc["bare"].get(k, 0))) for k in keys[:3]]
        W, r = data(i)
        flat = [[x for v in row for x in v] for row in W]
        bare = [
            [v if a == j else 0 for a in range(3) for v in K + [0, 0]] for j in range(3)
        ]
        assert fmpq_mat(flat).rank() == fmpq_mat(flat + bare).rank()
        clean = [e for e, row in enumerate(W) if not any(v for d in row for v in d[3:])]
        supports.append(set(range(16)) - set(clean))
        L = [
            [sum(v[l] * q for v, q in zip(W[e], (x, y, z))) for l in range(3)]
            for e in clean
        ]
        minors = [det(K, t, u).to_dict() for t, u in combinations(L, 2)]
        assert fmpq_mat([[m.get(k, 0) for k in powers(2)] for m in minors]).rank() == 6
        rows.append(K)
    assert all(det(*t) for t in combinations(rows, 3))
    assert set.intersection(*supports) == {15}
    return dict(zip(graphs, rows))


def perp(k):
    # Use precisely the earlier affine variable for comparing the 499 normalized septics.
    return [0, k[2], -k[1]], [-k[2], 0, k[0]]


def evaluate(W, t):
    from flint import fmpq_poly as P

    def sub(f):
        out = P()
        for (i, j, k), v in f.to_dict().items():
            out += v * (t[0] ** i) * (t[1] ** j) * (t[2] ** k)
        return out

    return [[sub(c) for c in row] for row in W]


def binary(W, k):
    from flint import fmpq_poly as P

    a, b = perp(k)
    return evaluate(W, [P([x, y]) for x, y in zip(a, b)]), b


def consistent(W, b):
    B = [[c(*b) for c in t] for t in W]
    return fmpq_mat(B).rank() == fmpq_mat([r[1:] for r in B]).rank()


def first_bad(W, K):
    from flint import fmpq_poly as P

    if len(K) == 2:
        a, b = K
        t = [a[j - 2] * b[j - 1] - a[j - 1] * b[j - 2] for j in range(3)]
        return int(consistent(W, t))
    U, b = binary(W, K[0])
    if consistent(W, b):
        return 1
    # The common divisor of all tetrad determinants detects rank <=2.
    common = P()
    for c in combinations(U, 3):
        common = common.gcd(det(*c))
    for f, r, s in U:
        if not (r or s):
            common = common.gcd(f)
    if not common:
        a, _ = perp(K[0])
        assert any(consistent(W, [u + j * v for u, v in zip(a, b)]) for j in range(12))
        return 1
    # Over each residue field compare full and last-two-column ranks separately.
    failures = []
    for f, e in common.numer().factor()[1]:

        def rank(cols):
            for n in reversed(range(1, len(cols) + 1)):
                for part in combinations(cols, n):
                    for rows in combinations(U, n):
                        mat = [[t[i] for i in part] for t in rows]
                        if n == 3:
                            minor = det(*mat)
                        if n == 2:
                            minor = mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
                        if n == 1:
                            minor = mat[0][0]
                        if minor % P(f):
                            return n
            return 0

        if rank([0, 1, 2]) == rank([1, 2]):
            failures.append(1 if f.degree() == 1 else 2 if real_count(f) else 3)
    return min(failures, default=0)


def corrections(doc, discs):
    K = low_tests()
    refs = json.loads((base / "direct_three.json").read_bytes())["classes"]
    assert len(refs) == 499
    for row in refs:
        i, S = row["tests"][0]
        f = det(*binary(system(S)[:3], K[i])[0]).numer()
        f //= f.content()
        if f.leading_coefficient() < 0:
            f = -f
        assert f.degree() == 7 and digest(list(map(str, f))) == row["sha256"]
        discs[row["sha256"]] = int(f.discriminant())
    joint = independence(doc["joint"], discs)
    pairs = []
    selections = [
        list(t) for t in combinations(range(16), 3) if list(t) not in doc["missing"]
    ]
    inputs = [(j, system(j)) for j in selections]
    for length in [1, 2]:
        for cols in combinations(graphs, length):
            A = [K[i] for i in cols]
            rows = [[j, first_bad(W, A)] for j, W in inputs]
            pairs.append(
                dict(
                    supplied=list(cols),
                    counts=[sum(not v or v > j for _, v in rows) for j in (1, 2, 3)],
                    first=next(j for j, v in rows if not v),
                    digest=digest(rows),
                )
            )
    assert pairs == doc["supplied"]
    return dict(joint=joint, counts=[r["counts"] for r in pairs], digest=digest(pairs))


def run(doc):
    distinct()
    bad = rejected(doc)
    entries = [(r["labels"], [r]) for r in doc["generic"]] + [
        (r["labels"], r["factors"]) for r in doc["split"]
    ]
    labels = doc["missing"] + [r[0] for r in doc["rational"]] + [r[0] for r in entries]
    assert sorted(labels) == [list(s) for s in combinations(range(16), 3)]
    discs = {}
    rows = [verify(t, f, discs) for t, f in sorted(entries)]
    factors = {h: n for _, _, L in rows for n, r, h in L}
    from collections import Counter

    sizes = sorted([k, v] for k, v in Counter(factors.values()).items())
    assert sizes == doc["distinct"]
    ranks = independence(doc["signs"], discs)
    return dict(
        reject=bad,
        accepted=len(rows),
        degrees=sizes,
        fields=ranks,
        bare=corrections(doc, discs),
        quotient_primes=sorted(Counter(p for t, p, L in rows).items()),
        real=sorted(Counter(sum(r for n, r, h in L) for t, p, L in rows).items()),
        digest=digest(rows),
    )


if __name__ == "__main__":
    doc = json.loads((base / "direct_four.json").read_bytes())
    print(json.dumps(run(doc), indent=2))
