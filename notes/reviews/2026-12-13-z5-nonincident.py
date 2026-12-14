"""Original resistance and Mellin controls on the three nonincident triangle placements."""

from importlib import import_module
from pathlib import Path
from itertools import combinations, product
from math import prod
import json, sys
from flint import fmpq as Q, fmpq_mat as Matrix
import networkx as nx

q = import_module("2026-12-13-z5-geometry")
g, m = q.g, q.m
base, path = m.base, m.path
high = import_module("2026-12-13-current195")
slots = {
    178: (24, 25, 26, 33, 34, 35, 36, 37, 38, 42, 43, 44, 45, 46),
    179: (15, 16, 17, 21, 22, 23, 30, 31, 32, 39, 40, 41, 45, 46),
    180: (15, 16, 17, 21, 22, 23, 30, 31, 32, 42, 43, 44, 45, 46),
}
routes = {
    r["index"]: r["route"]
    for r in json.loads((base.BULK / "path_bare.json").read_bytes())["rows"]
    if r["index"] in slots
}
m.routes.update(routes)


def verify_scalar(folder, index, slots=slots):
    route = routes[index]
    T = path.CORES[route["core"]]
    charts = [m.inverse(index, times[:11], slots[index]) for times in path.POINTS]

    def compare(times, rec):
        R = [None] * 11
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = Matrix(base.incidence(T, list(range(7))))
        scaled = Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**9

    tests = []
    for n in range(3, 7):
        for S in combinations(range(7), n):
            E = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(E) >= n and nx.is_connected(nx.Graph(T).subgraph(S)):
                tests.append((E, 9 * (len(E) - n + 1)))
    out = []
    for s in slots[index]:
        rec = json.loads((folder / f"{s}.scalar.json").read_bytes())
        meta = json.loads((folder / f"{s}.meta.json").read_bytes())
        assert rec["q"] == 9 and list(map(tuple, rec["core_edges"])) == T
        assert (
            len(rec["terms"]) == meta["scalar_terms"]
            and m.digest(rec) == meta["scalar_sha256"]
        )
        assert all(sum(a) == 45 and 0 < min(a) <= max(a) < 9 for a, _ in rec["terms"])
        margin = min(
            sum(a[i] for i in E) - bound for E, bound in tests for a, c in rec["terms"]
        )
        assert margin > 0
        vals = [compare(t, rec) for t in path.POINTS]
        assert vals == [v[s] for v, n in charts], s
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=margin,
                terms=len(rec["terms"]),
                digest=m.digest(rec),
            )
        )
    return dict(
        index=index, solves=sum(c for v, c in charts), cuts=len(tests), slots=out
    )


def verify_one(folder, slot, bank):
    def get(k):
        return json.loads((folder / f"{slot}.{k}.json").read_bytes())

    d, rec, plane = map(get, ("done", "scalar", "plane"))
    assert (
        m.digest(sorted(plane)) == d["plane_sha256"]
        and m.digest(rec) == d["scalar_sha256"]
    )
    assert len(plane) == d["plane_rows"] and not d["diagonal_terms"]
    values = []
    for setting in path.SETTINGS:
        data = dict(
            terms=((a + [8], c) for a, c in rec["terms"]),
            denominator=rec["denominator"],
        )
        values.append(high.angular(9, data, plane, setting))
    answer = path.euler(bank, plane, dict(index=slot, channels=d["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=d["plane_sha256"],
        angular=values,
        euler=answer,
    )


def tensor(i, d, slots=slots):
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
    if E[15] == [8, 9]:
        dip[45], dip[46] = 8, -8
    elif E[15] == [10, 11]:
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


def assemble(i, chart, parts, slots=slots):
    d = g.load(i)
    assert chart["index"] == d["index"] == i
    for j, v, r, z in zip(slots[i], d["integrals"], chart["slots"], parts, strict=True):
        assert j == v["slot"] == z["slot"] == r["slot"]
        assert v["scalar_sha256"] == r["digest"] and v["plane_sha256"] == z["digest"]
        assert v["channels"] == z["euler"]["channels"]
    return dict(chart=chart, planes=parts, tensor=tensor(i, d, slots))


b = import_module("2026-12-13-z5-binary")
indices = b.indices + tuple(slots)

from functools import cache
from collections import Counter
from flint import fmpq_poly
from math import isqrt


@cache
def traits(i):
    data = g.load(i)
    H = [[g.vector(v)[3:] for v in e] for e in data["currents"]]
    c = [e[0][0] for e in H]
    j = next(j for j, v in enumerate(c) if v)
    alpha = tuple(x[0] / c[j] for x in H[j])
    ratio = H[j][0][1] / c[j]
    assert all(e == [[z * t, z * t * ratio] for t in alpha] for e, z in zip(H, c))
    return alpha, ratio, sum(1 << k for k, w in enumerate(c) if w)


def test(state, alpha, same):
    if len(state) < 3:
        return (False,) * 3
    if same:
        H = [[r[3] * s + r[4] * t for s, t in zip(*alpha)] for r in state]
        if Matrix(H).rank() != Matrix(alpha).rank():
            return (False,) * 3
        P = [[fmpq_poly([v, -t]) for v, t in zip(r[:3], z)] for z, r in zip(H, state)]
        z = fmpq_poly([])
        for rows in combinations(P, 3):
            z = z.gcd(m.cofactor(rows))
        if not z:
            return (False,) * 3
        if z.degree() == 0:
            return (True,) * 3
        if z.degree() == 1:
            return (False,) * 3
        assert z.degree() == 2
        disc = z[1] ** 2 - 4 * z[2] * z[0]
        if disc < 0:
            return True, True, False
        t = int(disc.p * disc.q)
        return isqrt(t) ** 2 != t, False, False

    if Matrix([r[3:] for r in state]).rank() < 2:
        return (False,) * 3
    for mask in range(4):
        active = [j for j in (0, 1) if mask >> j & 1]
        inactive = [j for j in (0, 1) if j not in active]
        R = [list(r[:3]) + [r[3 + j] for j in active] for r in state]

        def forms(j):
            return list(alpha[j]) + [0] * len(active)

        R.extend(forms(j) for j in inactive)
        n = Matrix(R).rank()
        if n < 3 + len(active) and all(
            Matrix(R + [forms(j)]).rank() > n for j in active
        ):
            return (False,) * 3
    return (True,) * 3


def pair(i, j):
    X = g.pencil(g.load(i), g.load(j))
    a, r, _ = traits(i)
    c, s, _ = traits(j)
    columns = []
    for k in range(16):
        u, v = [g.coords(U[k]) for U in X]
        columns.append([(*u[:3], u[3], Q(0)), (*v[:3], Q(0), v[3])])
    states = {(): 0}
    subsets = [0]
    for block in columns:
        changes = []
        for state in tuple(states):
            h = m.member([*state, *block])
            changes.append(states.setdefault(h, len(states)))
        subsets.extend([changes[k] for k in subsets])
    matched = [test(k, (a, c), r == s) for k in states]
    assert len(subsets) == 65536
    return [{j for j, t in enumerate(subsets) if matched[t][col]} for col in range(3)]


def independent(i, j):
    """For separate charges the residual obstruction is at most linear."""
    X = g.pencil(g.load(i), g.load(j))
    a, r, h = traits(i)
    c, s, k = traits(j)

    def parts(rows, alpha):
        states = {(): 0}
        subsets = [0]
        for e in rows:
            y = g.coords(e)
            new = []
            for state in tuple(states):
                m1 = m.member([*state, tuple(y[:4])])
                new.append(states.setdefault(m1, len(states)))
            subsets.extend([new[f] for f in subsets])

        def criterion(state):
            if len(state) < 3:
                return None
            H = [
                [fmpq_poly([u, -row[3] * t]) for u, t in zip(row[:3], alpha)]
                for row in state
            ]
            z = fmpq_poly([])
            for M in combinations(H, 3):
                z = z.gcd(m.cofactor(M))
            if not z:
                return None
            assert z.degree() <= 1
            if not z.degree():
                return ()
            return (-z[0] / z[1],)

        tests = [criterion(state) for state in states]
        return [tests[n] for n in subsets]

    A, B = parts(X[0], a), parts(X[1], c)
    return {
        n
        for n, (v, w) in enumerate(zip(A, B))
        if n & h
        and n & k
        and (
            v == ()
            or w == ()
            or (r == s and v is not None and w is not None and v != w)
        )
    }


def larger(pad, common):
    def bits(labels):
        raw = bytearray(8192)
        for n in labels:
            raw[n // 8] |= 1 << (n % 8)
        return int.from_bytes(raw, "little")

    bysize = [bits(k for k in range(65536) if k.bit_count() == n) for n in range(17)]

    def summary(mask):
        count = [(mask & v).bit_count() for v in bysize]
        n = next(k for k, v in enumerate(count) if v)
        z = mask & bysize[n]
        first = (z & -z).bit_length() - 1
        return dict(
            size=n,
            count=count[n],
            first=[k for k in range(16) if first >> k & 1],
            digest=m.digest(count),
        )

    separation = {i: bits(pad[i]) for i in indices}
    rows = {i: traits(i) for i in indices}
    P = {}
    for k in range(65536):
        support = tuple(i for i in indices if rows[i][2] & k)
        P.setdefault(support, []).append(k)
    classes = {key: bits(labels) for key, labels in P.items()}

    def rank(T):
        return Matrix([list(rows[i][0]) for i in T]).rank() if T else 0

    patterns = []
    for n in range(10):
        for zero in combinations(indices, n):
            active = {i for i in indices if i not in zero}
            if rank(zero) < 3 and all(rank((*zero, i)) > rank(zero) for i in active):
                patterns.append(active)

    def r(S):
        return min(2, len({rows[i][1] for i in S}))

    records = []
    masks = {}
    for n in range(3, 10):
        group = []
        for S in combinations(indices, n):
            if not any(i in slots for i in S):
                continue
            good = 0
            for support, chosen in classes.items():
                if all(
                    r(A.intersection(S)) == r(A.intersection(S).intersection(support))
                    for A in patterns
                ):
                    good |= chosen
            allowed = good
            for i in S:
                allowed &= separation[i]
            assert common & good == common
            group.append(
                [
                    S,
                    masks.setdefault(good, len(masks)),
                    masks.setdefault(allowed, len(masks)),
                ]
            )
        records.append(dict(size=n, families=group))
    return dict(
        patterns=list(map(sorted, patterns)),
        classes=[summary(t) for t in masks],
        levels=records,
    )


def mixtures():
    v = json.loads((m.base.BULK / "v7_triangles.json").read_bytes())
    labels = tuple(v["indices"])
    full = Matrix(v["rows"] + v["extensions"]["rows"])
    assert full.det()

    def separates(i, L):
        z = list(range(12))
        for j, (a, b) in enumerate(m.base.DATA[i]["edges"]):
            if j in L:
                continue
            if z[a] == z[b]:
                return False
            z = [z[a] if e == z[b] else e for e in z]
        return len(set(z[-4:])) == 4

    good = [
        S for S in combinations(range(16), 8) if all(separates(i, S) for i in indices)
    ]
    assert good[0] == labels and len(good) == v["supports"] == 95
    results = []
    for case in v["certificates"]:
        i = case["index"]
        assert i in indices
        doc = g.load(i)
        bare = g.vector(doc["bare"])

        def coords(e):
            row = g.vector(e)
            w = row[0] / bare[0]
            return [w, row[1] - w * bare[1], row[2] - w * bare[2], row[3]]

        Y = Matrix([[c for e in doc["currents"][j] for c in coords(e)] for j in labels])
        assert Y.rank() == 8
        M = (full * Y).tolist()
        assert (
            Matrix([[v for k, v in enumerate(r) if k % 4] for r in M[:5]]).rank() == 5
        )
        terms = (m.s, m.x, m.y)

        def polynomials(r):
            return [sum(t * c for t, c in zip(terms, r[j::4])) for j in range(4)]

        X = [polynomials(r) for r in M]
        k = next(k for k in (3, 7, 11) if M[3][k])
        L = []
        for j, y in enumerate(X[:6]):
            if j == 3:
                continue
            v = [s - M[j][k] / M[3][k] * t for s, t in zip(y, X[3])]
            assert not v[3]
            L.append(v[:3])
        assert g.full(L) == 10
        f = m.cofactor(L[:3])
        d = f.to_dict()
        assert len(d) == 10
        p = case["prime"]

        def normalized(d):
            from math import gcd, lcm

            D = lcm(*(int(c.q) for c in d.values()))
            z = {k: int(v * D) for k, v in d.items()}
            h = gcd(*z.values())
            return [(a, b, c, (u // h) % p) for (a, b, c), u in z.items()]

        terms = sorted(tuple(map(int, t)) for t in normalized(d))

        def point(x, y, z):
            return sum(u * x**a * y**b * z**c for a, b, c, u in terms) % p

        assert point(0, 0, 1) and all(point(0, 1, j) for j in range(p))
        assert all(point(1, i, j) for i, j in product(range(p), repeat=2))
        results.append([i, p, p * p + p + 1, m.digest(terms)])
    assert set(indices) == {r[0] for r in results}
    return dict(supports=m.digest(good), profiles=results)


def summarize():
    allsets = set(range(65536))
    measures = [g.vector(g.load(i)["bare"]) for i in indices]
    assert all(not any(K[3:]) for K in measures)
    det = [str(Matrix([K[:3] for K in D]).det()) for D in combinations(measures, 3)]
    assert all(t != "0" for t in det)
    pad = {
        i: {k for k in allsets if g.separate(i, {j for j in range(16) if k >> j & 1})}
        for i in indices
    }
    pairs = []
    common = [allsets] * 3
    separate = allsets.copy()
    comparisons = []
    for i, j in combinations(indices, 2):
        ok = pair(i, j)
        J = independent(i, j)
        assert J <= ok[2]
        comparisons.append(dict(indices=[i, j], profile=b.details(J)))
        separate.intersection_update(J)
        common = [v & w for v, w in zip(common, ok)]
        if j in slots:
            assert ok[0] >= ok[1] >= ok[2]
            pairs.append(
                dict(
                    indices=[i, j],
                    profiles=[
                        dict(all=b.details(B), padded=b.details(B & pad[i] & pad[j]))
                        for B in ok
                    ],
                )
            )
        else:
            assert ok[0] == ok[2] == b.pair(i, j)[0]
    return dict(
        mixtures=mixtures(),
        arbitrary=comparisons,
        all_independent=b.details(separate),
        all_independent_padded=b.details(separate.intersection(*pad.values())),
        large_independent=b.details(
            {n for n in allsets if all(n & traits(i)[2] for i in indices)}
        ),
        larger=larger(pad, sum(1 << v for v in common[0])),
        triples=det,
        pairs=pairs,
        all_pairs=[b.details(v) for v in common],
        all_padded=[b.details(v.intersection(*pad.values())) for v in common],
    )


def run(root):
    bank = base.calibrate()
    rows = []
    for i, T in slots.items():
        folder = root / f"htf{i}"
        rows.append(
            assemble(
                i, verify_scalar(folder, i), [verify_one(folder, j, bank) for j in T]
            )
        )
    return dict(replays=rows, joint=summarize())


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
