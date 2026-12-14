"""Two grounded charts and direct monomial tests on all graph 173 labels."""

from importlib import import_module
from pathlib import Path
from math import prod
from itertools import combinations
from hashlib import sha256
import json, sys, gzip

u = import_module("2026-12-13-z5-nonincident")
m = u.m
slots = [40, 41, 45, 46, 47]
Q = m.Q
T = m.path.CORES["paired_unit"]
route = m.routes[173] = next(
    d["route"]
    for d in json.load(open(m.base.BULK / "path_bare.json"))["rows"]
    if d["index"] == 173
)


def cuttest():
    tests = []
    for n in range(3, 7):
        for S in combinations(range(7), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and m.nx.is_connected(m.nx.Graph(T).subgraph(S)):
                tests.append((edges, 9 * (len(edges) - n + 1)))
    ex = ",".join(
        "+".join(f"a[{j}]" for j in edges) + f"-{threshold}"
        for edges, threshold in tests
    )
    return tests, eval("lambda a:min(" + ex + ")")


def integral(times):
    R = [None] * 12
    for j, k in enumerate(route["target_slot"]):
        R[k] = times[j]
    inc = m.Matrix(m.base.incidence(T, list(range(7))))
    scaled = m.Matrix([[v * Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
    U = (inc.transpose() * scaled).det()
    powers = [[t ** (9 - i) for i in range(9)] for t in R]
    ex = "*".join(f"p[{j}][a[{j}]]" for j in range(12))
    return U, eval("lambda a,p=powers:" + ex, dict(powers=powers))


def stream(f, s, row):
    n = 0
    h = sha256()
    with gzip.open(f / f"{s}.scalar.jsonl.gz", "rb") as g:
        for l in g:
            n += 1
            h.update(l)
            a = l[2:25:2].translate(table)
            assert (
                l[25:27] == b"],"
                and len(a) == 12
                and sum(a) == 54
                and 0 < min(a) <= max(a) < 9
            )
            yield a, int(l[27:-2])
    assert n == row["scalar_terms"] and h.hexdigest() == row["scalar_sha256"]


table = bytes([(i - 48) % 256 for i in range(256)])


def verify_scalar(f):
    charts = [m.inverse(173, times, slots) for times in m.path.POINTS]
    tests, margin = cuttest()
    (U, func), (V, other) = map(integral, m.path.POINTS)
    out = []
    for s in slots:
        p = f / f"{s}.meta.json"
        row = json.loads(p.read_bytes())
        d = row["denominator"]
        w = 200
        x = y = 0
        for a, c in stream(f, s, row):
            x += c * func(a)
            y += c * other(a)
            w = min(w, margin(a))
        vals = [Q(x, d) / U**9, Q(y, d) / V**9]
        assert w > 0 and vals == [v[s] for v, n in charts], (
            w,
            vals,
            [v[s] for v, n in charts],
        )
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=w,
                terms=row["scalar_terms"],
                digest=row["scalar_sha256"],
            )
        )
    return dict(index=173, solves=sum(c for v, c in charts), cuts=len(tests), slots=out)


def one(f, slot, bank):
    rec = json.loads((f / f"{slot}.meta.json").read_bytes())
    row = json.loads((f / f"{slot}.done.json").read_bytes())
    plane = json.loads((p.z.Archive(f) / f"{slot}.plane.json").read_bytes())
    assert (
        m.digest(sorted(plane)) == row["plane_sha256"]
        and rec["scalar_sha256"] == row["scalar_sha256"]
        and len(plane) == row["plane_rows"]
    )
    values = [
        u.high.angular(
            9,
            dict(terms=stream(f, slot, rec), denominator=rec["denominator"]),
            plane,
            p,
        )
        for p in m.path.SETTINGS
    ]
    answer = m.path.euler(bank, plane, dict(index=slot, channels=row["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=row["plane_sha256"],
        angular=values,
        euler=answer,
    )


from itertools import product
from flint import fmpq_mat as M, fmpq_mpoly_ctx
from collections import Counter

p = import_module("2026-12-14-z5-path")
p.slots[173] = slots
A = fmpq_mpoly_ctx.get(("a", "b", "c"))
V = A.gens()


def setup():
    d = p.read(173)
    X = M([[1, 1, -1], [1, -1, 1], [1, -1, -1]])
    B = [X * M([p.coeff(x) for x in c]) for c in d["currents"]]
    e = [H.tolist() for H in B]
    K = p.coeff(d["bare"])
    W = M([K, e[13][1], e[15][1], e[13][2], e[15][2]]).inv()
    rows = [(H * W).entries() for H in B]
    T, r = M(rows).transpose().rref()
    assert r == 8
    T = T.tolist()[:8]
    I = [next(i for i, c in enumerate(v) if c) for v in T]
    G = p.space(rows)
    assert [
        M([v[5 * k : 5 * k + 5] for v in G] + [[1, 0, 0, 0, 0]]).rank()
        for k in range(3)
    ] == [2, 3, 3]
    return M(T).transpose().tolist(), M([rows[i] for i in I])


def mono(Z, d):
    # Rank d is witnessed by a monomial in the span of the d-minors.
    def explode(W):
        if len(W) == 1:
            return W[0][0]
        return sum(
            (-1) ** j * e * explode([r[:j] + r[j + 1 :] for r in W[1:]])
            for j, e in enumerate(W[0])
            if e
        )

    rows = []
    for U in combinations(Z, d):
        for J in combinations(range(len(Z[0])), d):
            z = explode([[r[j] for j in J] for r in U])
            if not z:
                continue
            t = z.to_dict()
            if len(t) == 1:
                return 1
            rows.append(t)
    keys = set(x for t in rows for x in t)
    if rows:
        C = p.space([[r.get(k, 0) for k in keys] for r in rows])
        if any(sum(bool(v) for v in r) == 1 for r in C):
            return 2
    return 0


profile = Counter()


def classify(A):
    R = [M(3, 5, a) for a in A]
    score = 2
    for bare in (True, False):
        start = int(bare)
        if bare:
            R = [M([r[1:] for r in H.tolist()]) for H in R]
        else:
            R = [M(3, 5, a) for a in A]
        for n in (1, 2, 3):
            for J in combinations(range(3), n):
                rank = min(4, sum([1, 2, 2][k] for k in J)) + (not bare)

                def bad(b):
                    h = M(1, 3, [b[k] if k in J else 0 for k in range(3)])
                    return M([(h * D).entries() for D in R]).rank() < rank

                if bad([1, 1, 1]):
                    profile["direct"] += 1
                    return int(not bare)
                Z = [
                    [sum(V[k] * D[k, l] for k in J) for l in range(5 - start)]
                    for D in R
                ]
                q = mono(Z, rank)
                if not q:
                    if any(bad(b) for b in product((1, -1), repeat=3)):
                        profile["signed_loss"] += 1
                        return int(not bare)
                    raise AssertionError((bare, A, J))
                profile[f"mono_{q}"] += 1
    return score


def line(m, rays):
    Z = [q for i, q in enumerate(rays) if (m >> i) & 1]
    K = tuple(j for j, t in enumerate(Z[0]) if t)
    i, j = next(
        (i, j)
        for i, j in combinations(K, 2)
        if all(q[i] * q[j] == Z[0][i] * Z[0][j] for q in Z)
    )
    return K, V[i] - Z[0][i] * Z[0][j] * V[j]


def test(M0, flag, K, L):
    W = [[r[5 * k + flag : 5 * k + 5] for k in range(3)] for r in M0]
    for w in (1, 2, 3):
        for J in combinations(range(3), w):
            Z = [[sum(r[k][j] * V[k] for k in J) for j in range(5 - flag)] for r in W]
            rank = min(4, sum([1, 2, 2][j] for j in J)) + 1 - flag
            if K == J:
                Z0 = [[x for x in y] for y in Z]

                def minor(X):
                    if len(X) == 1:
                        return X[0][0]
                    return sum(
                        (-1) ** j * u * minor([r[:j] + r[j + 1 :] for r in X[1:]])
                        for j, u in enumerate(X[0])
                        if u
                    )

                aset = [
                    minor([[z[h] for h in T] for z in R])
                    for R in combinations(Z0, rank)
                    for T in combinations(range(5 - flag), rank)
                ]
                q = [divmod(b, L) for b in aset if b]
                if not q or any(t for a, t in q):
                    return False
                if not any(len(a.to_dict()) == 1 for a, t in q):
                    return False
            elif not mono(Z, rank):
                return False
    return True


def suite(Ms):
    rays = [
        q
        for q in product((0, 1, -1), repeat=3)
        if any(q) and next(c for c in q if c) == 1
    ]
    assert len(rays) == 13
    masks = set()
    proof = {}
    for labels, R, v in Ms:
        if v > 1:
            continue
        matrices = [M(3, 5, r) for r in R]
        for j in range(1 - v, -1, -1):

            w = 0
            for k, q in enumerate(rays):
                Z = M([(M(1, 3, q) * a).entries()[j:] for a in matrices])
                if (
                    Z.rank()
                    < min(5, 1 + int(bool(q[0])) + 2 * sum(bool(e) for e in q[1:])) - j
                ):
                    w |= 1 << k
            assert w
            masks.add(w)
            if w not in proof and (w.bit_count() == 1 or w in (768, 2304, 6144, 4608)):
                K, L = line(w, rays)
                if test(R, j, K, L):
                    proof[w] = [labels, bool(j), K, str(L)]
    assert len(proof) == 10
    for n in range(1, 14):
        ok = [
            I
            for I in combinations(range(13), n)
            if all(sum(1 << i for i in I) & mask for mask in masks)
        ]
        if ok:
            return dict(
                masks=len(masks),
                witnesses=list(proof.values()),
                minimal=n,
                count=len(ok),
                solutions=[[rays[i] for i in T] for T in ok],
                forced=[rays[i] for i in range(13) if 1 << i in masks],
            )
    raise ArithmeticError


def counts():
    L, B = setup()
    test = json.loads((p.d / "directions173.json").read_bytes())
    seen = {}
    reps = {}
    h = sha256()
    table = []
    for n in range(4, 17):
        v = [0] * 3
        for I in combinations(range(16), n):
            W = p.space([L[i] for i in I])
            if W not in seen:
                reps[W] = I
                seen[W] = classify((M(W) * B).tolist())
            s = seen[W]
            padded = bool(s and p.padded(173, I))
            assert not padded or s == 2
            h.update(f"{I}:{s}:{int(padded)}\n".encode())
            v[0] += bool(s)
            v[1] += s == 2
            v[2] += padded
        table.append([n, *v])
        assert table[-1] == test["counts"][n - 4]
    assert h.hexdigest() == test["digest"]
    return dict(
        table=table,
        suite=suite((reps[W], (M(W) * B).tolist(), v) for W, v in seen.items()),
        spaces=Counter(seen.values()),
        proof=profile,
        digest=h.hexdigest(),
    )


def read(f):
    if "--reuse" in sys.argv:
        q = json.loads((f / "check_chart.json").read_bytes())
        stack = []
        for z, s in zip(q["slots"], slots, strict=True):
            with gzip.open(f / f"{s}.scalar.jsonl.gz", "rb") as stream_:
                h = sha256()
                while block := stream_.read(1 << 20):
                    h.update(block)
            t = json.loads((f / f"{s}.meta.json").read_bytes())
            assert (
                h.hexdigest() == t["scalar_sha256"] == z["digest"]
                and t["scalar_terms"] == z["terms"]
            )
            v = json.loads((f / f"{s}.done.json").read_bytes())
            a = json.loads((p.z.Archive(f) / f"{s}.plane.json").read_bytes())
            b = json.loads((f / f"check_{s}.json").read_bytes())
            assert (
                v["scalar_sha256"] == z["digest"]
                and m.digest(sorted(a)) == v["plane_sha256"] == b["digest"]
            )
            assert v["channels"] == b["euler"]["channels"] and v["plane_rows"] == b[
                "rows"
            ] == len(a)
            stack.append(b)
        return q, stack
    q = verify_scalar(f)
    bank = m.base.calibrate()
    return q, [one(f, s, bank) for s in slots]


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                integrals=p.tensor(173, read(Path(sys.argv[1]) / "htf173")),
                counts=counts(),
            ),
            indent=1,
        )
    )
