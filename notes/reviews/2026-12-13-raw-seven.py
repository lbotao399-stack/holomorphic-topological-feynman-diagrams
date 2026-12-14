"""A separate lower certificate using line pencils and Sturm remainders."""

import json, sys, math, hashlib
from pathlib import Path
from itertools import combinations
from flint import fmpz_mat as Z, fmpq as Q, fmpz_poly as poly

root = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)


def read(path):
    return json.loads(path.read_bytes())


def digest(items):
    return hashlib.sha256(json.dumps(items).encode()).hexdigest()


def kernels(g):
    D = [[int(a == i) - int(b == i) for a, b in g["original_edges"]] for i in range(11)]
    H = g["full_balanced_sources"]

    def basis(X, k):
        M, r = Z(X).nullspace()
        assert r == k
        return [row[:r] for row in M.tolist()[:16]]

    return basis(D, 5), basis([row + h for row, h in zip(D, H)], 8)


def remove(table):
    cand = list(combinations(range(16), 6))
    stages = []
    for g in table[::-1]:
        if not g["classification"].startswith("R") or not any(
            map(Q, g["channels"].values())
        ):
            continue
        X, F = kernels(g)
        want = 3 if g["classification"] == "R1" else 4
        left = [
            S
            for S in cand
            if Z([X[e] for e in S]).rank() >= want
            and (want == 4 or Z([F[e] for e in S]).rank() >= 4)
        ]
        if len(left) < len(cand):
            stages.append([g["index"], len(left)])
        cand = left
    assert len(cand) == 1700
    return cand, dict(numbers=stages, surviving_digest=digest(cand))


def primitive(values):
    g = math.gcd(*values) or 1
    return [int(v // g) for v in values]


def integer(v):
    d = math.lcm(*(int(x.q) for x in v))
    return primitive([int(x * d) for x in v])


def extract(rec):
    k = list(map(Q, rec["bare"]))
    assert len(k) == 4 and k[-1]
    F = []
    J = []
    for R in rec["all_currents"]:
        u = [list(map(Q, v)) for v in R]
        F.append(integer(sum(u, [])))
        J.append(integer([r[j] * k[3] - r[3] * k[j] for r in u for j in range(3)]))
    return J, F


def sturm(f):
    def var(signs):
        return sum(a != b for a, b in zip(signs, signs[1:]))

    def positive(f):
        return 1 if f.leading_coefficient() > 0 else -1

    p = f
    q = f.derivative()
    neg = []
    pos = []
    while True:
        pos.append(positive(p))
        neg.append((-1) ** p.degree() * pos[-1])
        if p.degree() == 0:
            break
        if not q:
            return None
        r = p
        while r.degree() >= q.degree():
            r = abs(q.leading_coefficient()) * r - positive(
                q
            ) * r.leading_coefficient() * q.left_shift(r.degree() - q.degree())
            if r:
                r = r // r.content()
        p, q = q, -r
    return var(neg) - var(pos)


def eliminant(A, d, pair):
    a, b = pair
    D = d * (d + 1) // 2

    def line(t):
        L = []
        for k in range(d + 1):
            rows = [
                [
                    (1 + a * k) * v[j] + (t + b * k) * v[j + d] + k * v[j + 2 * d]
                    for j in range(d)
                ]
                for v in A
            ]
            L.append([Z(rows[:m] + rows[m + 1 :]).det() for m in range(d + 1)])
        return Z(L).det()

    values = [line(t) for t in range(D + 1)]
    p = poly([])
    term = poly([1])
    for i in range(D + 1):
        p += term * values[0] * (math.factorial(D) // math.factorial(i))
        term *= poly([-i, 1])
        values = [y - x for x, y in zip(values, values[1:])]
    if p.degree() != D:
        return
    return p // p.content()


def test(A, d, pair):
    f = eliminant(A, d, pair)
    if f is None:
        return
    n = sturm(f)
    if n is not None:
        return [list(pair), n, digest([hex(int(x)) for x in f.coeffs()])]


def proof(A, S, d):
    cols = []
    for i in S:
        if Z([A[j] for j in cols + [i]]).rank() > len(cols):
            cols.append(i)
    assert len(cols) == d + 1, (d, len(cols))
    for pair in [(0, 0), (1, 2), (2, -3), (-5, 7)]:
        v = test([A[j] for j in cols], d, pair)
        if v is not None:
            return [cols] + v
    raise AssertionError((S, d))


def run(archive):
    collected = (
        {}
        if archive
        else {
            r["index"]: r
            for name in ("prior", "wheels", "wheel_r35")
            for r in read(root / "first" / (name + ".json"))
        }
    )
    table = read(root / "kernels.json")
    T, info = remove(table)
    groups = []
    signatures = {}
    final = {}
    cert = []
    for g in table:
        i = g["index"]
        if (
            i > 506
            or g["classification"] != "R3"
            or not any(map(Q, g["channels"].values()))
        ):
            continue
        rec = read(archive / str(i) / "wheel.json") if archive else collected[i]
        assert rec["index"] == i
        J, F = extract(rec)
        if i in [435, 445, 501]:
            final[i] = F
        X, _ = kernels(g)
        skipped = []
        families = {}
        for S in T:
            reduced, _, r = Z([X[j] for j in S]).rref()
            if r == 5:
                skipped.append(S)
            else:
                assert r == 4
                key = tuple(primitive(reduced.entries()))
                families.setdefault(key, []).append(S)
        for key, Ss in families.items():
            v = proof(J, Ss[0], 3)
            if not v[2]:
                skipped.extend(Ss)
                continue
            base = [J[j] for j in v[0]]
            assert (
                Z(base + [J[e] for e in set.union(*(set(U) for U in Ss))]).rank() == 4
            )
            unsigned = min(key, tuple(-x for x in key))
            assert signatures.setdefault((i, unsigned), v[2]) == v[2]
            groups.append([i, len(Ss), *v])
        T = sorted(skipped)

    assert [list(signatures.values()).count(j) for j in (2, 4, 6)] == [43, 68, 15]
    assert len(T) == 5
    for S, i in zip(T, [445, 501, 435, 445, 445]):
        v = proof(final[i], S, 4)
        assert v[2] > 0
        cert.append([S, i, *v])
    return dict(topology=info, quotients=groups, last=cert)


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]) if len(sys.argv) > 1 else None), indent=1))
