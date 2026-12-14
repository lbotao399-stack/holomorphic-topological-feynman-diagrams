"""Fixed ordered integer current measurements via nested finite-field certificates."""

from flint import nmod_mat as M, nmod_poly as P, fmpq as Q
from itertools import product, combinations, count
from math import isqrt
from pathlib import Path
import json

from hashlib import sha256
from argparse import ArgumentParser

HERE = Path(__file__).resolve().parent
SUPPORT = (0, 1, 3, 4, 6, 7, 10, 12, 13, 15)
RESERVE = 2147483647


def digest(obj):
    return sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def primes():
    for n in count(1009, 2):
        if all(n % k for k in range(3, isqrt(n) + 1, 2)):
            yield n


def residues(rec, d, p):
    def take(q):
        x = Q(q)
        return int(x.p) * pow(int(x.q), -1, p) % p

    K = list(map(take, rec["bare"][: 1 + d]))
    if not K[0]:
        raise ValueError("prime on chart boundary")
    rows = []
    for row in rec["all_currents"]:
        z = []
        for v in row:
            v = list(map(take, v[: 1 + d]))
            z += [v[0]] + [(K[0] * a - b * v[0]) % p for a, b in zip(v[1:], K[1:])]
        rows.append(z)
    return rows


def dual(rows, d, p):
    W = M([[x for j, x in enumerate(rows[e]) if j % (d + 1)] for e in SUPPORT], p)
    T, r = W.nullspace()
    return [[int(x) for x in row] for row in T.transpose().tolist()[:r]]


def expand(w, g):
    return [int(w[i]) for i in range(g.degree())]


def cross(y, z, f):
    return [(y[k - 2] * z[k - 1] - y[k - 1] * z[k - 2]) % f for k in range(3)]


def sextic(C, p):
    T = [(3 - i, i - j, j) for i in range(4) for j in range(i + 1)]
    F = []
    for rows in combinations(C, 3):
        w = [0] * 10
        for t in product(range(3), repeat=3):
            v = [r[3 * j : 3 * j + 3] for r, j in zip(rows, t)]
            l = T.index(tuple(t.count(i) for i in range(3)))
            w[l] += int(M(v, p).det())
        F.append([z % p for z in w])
    H = (-M([v[6:] for v in F], p).inv() * M([v[:6] for v in F], p)).tolist()
    R = [[int(i == j) for j in range(6)] for i in range(6)] + H
    U = M([R[T.index((a - 1, b + 1, c))] for a, b, c in T[:6]], p)
    J = U**0
    rows = []
    for j in range(6):
        rows.append(J.tolist()[0])
        J = J * U
    V = M([R[2]], p) * M(rows, p).inv()
    return U.charpoly(), P([int(x) for x in V.entries()], p)


def find(C, p, d, k):
    t = P([0, 1], p)
    if d == 3:
        if len(C) != 4:
            return None
        f, h = sextic(C, p)
        for g, m in sorted(f.factor()[1], key=lambda z: expand(z[0], z[0])):
            if m != 1 or g.degree() != k:
                continue
            s = [t**0, t, h % g]
            if M([expand(x, g) for x in s], p).rank() < 3:
                continue
            Z = [
                [(r[j] + t * r[j + 3] + s[2] * r[j + 6]) % g for j in range(3)]
                for r in C
            ]
            for y, z in combinations(Z, 2):
                v = cross(y, z, g)
                if M([expand(x, g) for x in v], p).rank() == 3:
                    assert all(
                        not (sum(a * b for a, b in zip(row, v)) % g) for row in Z
                    )
                    return s, v, g
    else:
        for q in range(1, p):
            g = t**3 + t + q
            if all(h.degree() == 3 for h, m in g.factor()[1]):
                break
        if not all(h.degree() == 3 for h, m in g.factor()[1]):
            return None
        if d == 1:
            return [t**0, t, t**2], [t**0], g
        v = [t**0, t]
        Z = [[t * r[j + 1] + r[j] for j in range(0, 6, 2)] for r in C]
        if len(Z) == 1:
            s = [t**0, t, t**2]
            v = [
                sum(z * a for z, a in zip(s, C[0][1::2])),
                -sum(z * a for z, a in zip(s, C[0][0::2])),
            ]
            if M([expand(x, g) for x in v], p).rank() == 2:
                return s, v, g
            return None
        if len(Z) != 2:
            return None
        s = cross(*Z, g)
        if M([expand(x, g) for x in s], p).rank() == 3:
            return s, v, g


def lift(pool, values, p):
    H = M(pool, p)
    E, r = H.transpose().rref()
    I = [next(i for i, x in enumerate(row) if x) for row in E.tolist()[:r]]
    R = M([pool[j] for j in I], p)
    E, r = R.rref()
    J = [next(i for i, x in enumerate(row) if x) for row in E.tolist()[:r]]
    J0 = (
        M([[row[j] for j in J] for row in values], p)
        * M([[row[j] for j in J] for row in R.tolist()], p).inv()
    ).tolist()
    out = M(
        [[row[I.index(j)] if j in I else 0 for j in range(len(pool))] for row in J0], p
    )
    assert out * H == M(values, p)
    return [[int(x) for x in row] for row in out.tolist()]


def test(rec, d, k, pr):
    for p in pr:
        assert p < RESERVE
        try:
            rows = residues(rec, d, p)
            C = dual(rows, d, p)
            w = find(C, p, d, k)
        except (ValueError, ZeroDivisionError):
            continue
        if not w:
            continue
        s, v, g = w
        if d < k:
            for j in range(k):
                if (
                    M([expand(z, g) for z in [P([0, 1], p) ** j] + v], p).rank()
                    == d + 1
                ):
                    break
            v = [P([0, 1], p) ** j] + v
        else:
            v = [P([], p)] + v
        values = [expand((x * y) % g, g) for x in s for y in v]
        R = M(values, p).transpose().tolist()
        coeff = lift([rows[j] for j in SUPPORT], R, p)
        assert g.degree() == k and all(h.degree() == k for h, e in g.factor()[1])
        assert M([expand(w, g) for w in s], p).rank() == 3
        assert M([expand(w, g) for w in v], p).rank() == min(d + 1, k)
        assert d < k or not v[0]
        return (
            p,
            dict(
                poly=list(map(int, g)),
                source=[expand(w, g) for w in s],
                channels=[expand(w, g) for w in v],
            ),
            coeff,
        )


def get(path):
    return json.loads(path.read_bytes())


def cases(archive):
    rows = {}
    for rec in get(HERE.parents[1] / "five-loop-twistor-sp/kernels.json"):
        rows[rec["index"]] = dict(
            index=rec["index"],
            bare=[rec["K"]],
            all_currents=[[[z] for z in e] for e in rec["currents"]],
        )
    for f in (HERE.parents[1] / "five-loop-twistor-polynomial").glob("current_*.json"):
        rec = get(f)
        rows[rec["index"]] = dict(
            index=rec["index"],
            bare=[rec["bare"]],
            all_currents=[[[z] for z in e] for e in rec["original_first_currents"]],
        )
    records = get(HERE / "first.json")
    if archive:
        records.extend(get(p) for p in archive.glob("*/wheel.json"))
    else:
        for name in (
            "wheels",
            "prior",
            "wheel_r14",
            "wheel_r24",
            "wheel_r25",
            "wheel_r35",
        ):
            records.extend(get(HERE / (name + ".json")))
    for r in records:
        assert r["index"] not in rows
        rows[r["index"]] = r
    L = get(HERE.parent / "kernels.json")
    for row in L:
        d = {"SP": 0, "B": 0, "R1": 1, "R2": 2, "R3": 3}[row["classification"]]
        i = row["index"]
        k = [row["channels"][str(x)] for x in (0, 3, 5, 7)]
        if not any(map(Q, k)):
            continue
        if archive and i not in rows:
            continue
        r = rows[i]
        assert r["bare"][: d + 1] == k[: d + 1] and not any(map(Q, k[d + 1 :]))
        assert all(not any(map(Q, w[d + 1 :])) for e in r["all_currents"] for w in e)
        yield row, r, d


def base():
    p = RESERVE
    return [[int(digest(["twistor", i, j]), 16) % p for j in SUPPORT] for i in range(8)]


def generic(V, r, d, legend):
    p = RESERVE
    X = M(V, p)
    T = M([row for j, row in enumerate(residues(r, d, p)) if j in SUPPORT], p)
    # Keep the column order of the linear combinations explicit.
    assert list(SUPPORT) == sorted(SUPPORT)
    Y = (X * T).tolist()
    edges = legend["original_edges"]
    S = legend["full_balanced_sources"]
    top = [
        [int(i == u) - int(i == v) for u, v in edges] + [-z for z in S[i]]
        for i in range(11)
    ]
    bottom = [
        [row[SUPPORT.index(j)] if j in SUPPORT else 0 for j in range(16)] + [0] * 3
        for row in V
    ]
    det = int(M(top + bottom, p).det())
    assert det
    out = [det]
    for start in range(1 + int(d > 0)):
        m = d + 1 - start
        vals = []
        for a in range(m + 1):
            for b in range(m + 1 - a):
                R = [
                    [
                        r[j] + a * r[d + 1 + j] + b * r[2 * d + 2 + j]
                        for j in range(start, d + 1)
                    ]
                    for r in Y[: m + 2]
                ]
                vals.append([M(list(W), p).det() for W in combinations(R, m)])
        z = int(M(vals, p).det())
        assert z
        out.append(z)
    return out


def run(archive):
    pr = primes()
    initial = base()
    p0 = RESERVE
    output = [list(r) for r in initial]
    tests = []
    counts = [0] * 4
    history = []
    records = sorted(cases(archive), key=lambda z: (z[2], z[0]["core"], z[0]["index"]))
    for legend, r, d in records:
        i = legend["index"]
        counts[d] += 1
        row = dict(index=i, level=d, primes=[], generic=generic(initial, r, d, legend))
        tests.append(row)
        certificates = []
        for k in ([] if d == 0 else [3] if d < 3 else [3, 4]):
            p, proof, R = test(r, d, k, pr)
            row["primes"].append(p)
            certificates.append(proof)
            history.append((p, R))
            u = pow(p0, -1, p)
            for old, new in zip(output, R):
                for j, x in enumerate(new):
                    old[j] += p0 * ((x - old[j]) * u % p)
            p0 *= p
        row["local"] = digest(certificates)
    # A common modulus lets the reserve congruence and every local
    # witness be checked on the final eight rows at once.
    assert all(
        x % RESERVE == y for row, V in zip(output, initial) for x, y in zip(row, V)
    )
    for p, R in history:
        assert all(x % p == y for row, V in zip(output, R) for x, y in zip(row, V))
    if not archive:
        assert counts == [109, 196, 167, 61]
    return dict(
        counts=counts,
        support=SUPPORT,
        reserve=RESERVE,
        modulus=hex(p0),
        matrix=[[hex(x) for x in row] for row in output],
        tests=tests,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--archive", type=Path)
    a = parser.parse_args()
    print(json.dumps(run(a.archive), indent=1))
