"""Reconstruct finite-field actions from the integer measurements alone."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product, islice, count
from math import isqrt, prod, lcm
from pathlib import Path
from argparse import ArgumentParser
import json
from flint import nmod_mat as M, nmod_poly as P, fmpq_mat as D, fmpq as q, fmpz_poly

ROOT = Path(__file__).resolve().parents[2] / "explore/circuit-general"
HOME = ROOT / "twistor-completion/first"


def records(archive):
    out = {}
    for y in json.loads((ROOT / "five-loop-twistor-sp/kernels.json").read_bytes()):
        out[y["index"]] = [[[q] for q in row] for row in y["currents"]]
    for f in (ROOT / "five-loop-twistor-polynomial").glob("current_*.json"):
        y = json.loads(f.read_bytes())
        out[y["index"]] = [[[q] for q in row] for row in y["original_first_currents"]]
    for name in [
        "first",
        "prior",
        "wheels",
        "wheel_r14",
        "wheel_r24",
        "wheel_r25",
        "wheel_r35",
    ]:
        path = HOME / (name + ".json")
        if archive and not path.exists():
            continue
        for y in json.loads(path.read_bytes()):
            out[y["index"]] = y["all_currents"]
    if archive:
        for f in archive.glob("*/wheel.json"):
            y = json.loads(f.read_bytes())
            out[y["index"]] = y["all_currents"]
    return out


def prime(p):
    return p > 2 and p % 2 == 1 and all(p % j for j in range(3, isqrt(p) + 1, 2))


def mix(T, E, X, K, p):
    def mod(t):
        q = Fraction(t)
        return q.numerator * pow(q.denominator, -1, p) % p

    Z = M([[a % p for a in row] for row in X], p)
    d = len(K)
    R = Z * M([[mod(c) for col in T[e] for c in col[:d]] for e in E], p)
    R = [[[int(R[j, i * d + k]) for k in range(d)] for i in range(3)] for j in range(8)]
    k = list(map(mod, K))
    assert k[0]
    W = [[[(v[i] * k[0] - v[0] * k[i]) % p for i in range(1, d)] for v in A] for A in R]
    return R, W


def irreducible(poly, p, k):
    # k is either 3 or 4. Exclude fixed points of the prime-index Frobenius power.
    t = P([0, 1], p)

    def frob(x):
        n = p
        y = P([1], p)
        while n:
            if n & 1:
                y = (y * x) % poly
            n //= 2
            x = (x * x) % poly
        return y

    x = t
    for i in range(k):
        x = frob(x)
        if i + 1 == k // 2 and (x - t).gcd(poly).degree() != 0:
            return False
    return x == t


def field(R, p, k):
    m = len(R[0][0])
    if k == 3:
        maps = [M([[v[r] for v in row] for row in R[:k]], p) for r in range(m)]
    else:
        assert k == 4 and m == 4
        maps = [M([row[i] for row in R[:k]], p) for i in range(3)]
    inverse = maps[0].inv()
    operators = [A * inverse for A in maps]
    assert M([list(V.entries()) for V in operators], p).rank() == len(operators)
    assert all(X * Y == Y * X for X, Y in combinations(operators, 2))
    for j, A in enumerate(operators[1:], 1):
        f = A.charpoly()
        if irreducible(f, p, k):
            return [j, list(map(int, f))]
    raise ArithmeticError("no generator")


def quartic(T, E, X, R, p):
    # A real quartic obstruction from a rational pencil.
    Q = D(X[:4])
    A = [Q * D([T[e][i][:4] for e in E]) for i in range(3)]
    B = [M([v[i] for v in R[:4]], p) for i in range(3)]
    inverse = B[0].inv()
    sign = A[0].det() > 0
    for m in range(1, 9):
        for i, j, k in product(range(-m, m + 1), repeat=3):
            if (i, j, k) < (0, 0, 0) or max(abs(i), abs(j), abs(k)) != m:
                continue
            det = (A[0] * i + A[1] * j + A[2] * k).det()
            if not det or (det > 0) == sign:
                continue
            op = (B[0] * i + B[1] * j + B[2] * k) * inverse
            f = op.charpoly()
            if irreducible(f, p, 4):
                return [i, j, k]
    raise ArithmeticError("no real pencil")


def symbol(R, p):
    m = len(R[0][0])
    assert 1 <= m <= 4
    words = {
        u: [v for v in product(range(3), repeat=m) if tuple(sorted(v)) == u]
        for u in product(range(3), repeat=m)
        if tuple(sorted(u)) == u
    }
    poly = []
    for rows in combinations(R[: m + 2], m):
        values = []
        for vectors in words.values():
            z = sum(
                int(M([row[i] for row, i in zip(rows, v)], p).det()) for v in vectors
            )
            values.append(z % p)
        poly.append(values)
    D = int(M(poly, p).det())
    assert D
    return D


def spectrum(data, table, inputs, pencils):
    H = data["support"]
    X = D([[int(x, 16) for x in row] for row in data["matrix"][:4]])
    delta = []
    tests = Counter()

    def obstruction(V):
        g = V.charpoly()
        den = lcm(*(int(x.q) for x in g))
        f = fmpz_poly([int(den * x) for x in g])
        n = f.degree()
        disc = int(f.resultant(f.derivative()) // f[n]) * (-1) ** (n * (n - 1) // 2)
        assert disc
        delta.append(disc)
        if n == 4:
            e, d, c, b, a = map(int, f)
            cubic = [4 * a * c * e - a * d * d - b * b * e, b * d - 4 * a * e, -c, 1]
            for r in range(3, 4096, 2):
                if prime(r) and irreducible(P([z % r for z in cubic], r), r, 3):
                    tests[r] += 1
                    break
            else:
                raise ArithmeticError("no resolvent witness")

    for R in data["tests"]:
        d = R["level"]
        if not d:
            continue
        i = R["index"]
        v = [X * D([inputs[i][h][k][: d + 1] for h in H]) for k in range(3)]
        z = [q(table[i]["channels"][str(j)]) for j in (0, 3, 5, 7)][: d + 1]
        for bare in range(1 + (d > 1)):
            m = d + 1 - bare
            r = max(m, 3)
            u = [
                D(
                    [
                        [
                            a[j] if not bare else z[0] * a[j] - z[j] * a[0]
                            for j in range(bare, d + 1)
                        ]
                        for a in t.tolist()[:r]
                    ]
                )
                for t in v
            ]
            if m == 2:
                E, F = [D([[a[j, k] for a in u] for j in range(r)]) for k in range(2)]
            elif m == 3:
                E, F = u[:2]
            else:
                E = u[0]
                a, b, c = pencils[i]
                F = u[0] * a + u[1] * b + u[2] * c
            obstruction(F * E.inv())
    # Evaluate a common list of small primes. Reduce by their product first.
    size = len(delta)
    primes = list(islice((p for p in count(1000003, 2) if prime(p)), size + 128))
    primes_product = prod(primes)
    residues = [z % primes_product for z in delta]
    basis = {}
    used = []
    for p in primes:
        row = 0
        for z in residues:
            a = z % p
            if not a:
                break
            row = (row << 1) | int(pow(a, (p - 1) // 2, p) == p - 1)
        else:
            while row:
                j = row.bit_length()
                if j not in basis:
                    basis[j] = row
                    used.append(p)
                    break
                row ^= basis[j]
            if len(basis) == size:
                break
    assert len(basis) == size
    return dict(
        rank=len(used),
        last=used[-1],
        sha256=sha256(json.dumps(used).encode()).hexdigest(),
        resolvents=sorted(tests.items()),
    )


def smooth(values, m, V, p):
    # At degree 3(m-2)+1 test the ideal of the three partial derivatives.
    N = 3 * m - 5

    def mons(d):
        return [(d - a - b, a, b) for a in range(d + 1) for b in range(d - a + 1)]

    coeff = V[m] * M([[int(u[i]) for i in range(m + 1)] for u in values[: m + 1]], p)
    poly = {
        (m - x - y, x, y): int(coeff[x, y])
        for x, y in product(range(m + 1), repeat=2)
        if x + y <= m
    }
    rows = []
    exps = {u: i for i, u in enumerate(mons(N))}
    for j, v in product(range(3), mons(N - m + 1)):
        a = [0] * len(exps)
        for w, c in poly.items():
            if not w[j]:
                continue
            k = tuple(v[i] + w[i] - int(i == j) for i in range(3))
            a[exps[k]] = (c * w[j]) % p
        rows.append(a)
    assert M(rows, p).rank() == len(exps)


def universal_curves(data, table, inputs):
    p = data["reserve"]
    H = data["support"]
    X = [[int(x, 16) for x in row] for row in data["matrix"]]
    V = {
        m: M([[pow(i, j, p) for j in range(m + 1)] for i in range(m + 1)], p).inv()
        for m in [3, 4, 9, 12, 16]
    }
    curves = []

    def polynomial(W, fill=0):
        m = len(W[0][0])
        if m == 2:
            W = [
                [
                    [
                        *v,
                        int(sha256(f"{i},{fill},{h},{k}".encode()).hexdigest(), 16) % p,
                    ]
                    for k, v in enumerate(row)
                ]
                for h, row in enumerate(W[:3])
            ]
            m = 3
        V0, V1, V2 = [M([r[j] for r in W[:m]], p) for j in range(3)]
        assert V2.det()
        vals = []
        for x in range(17):
            z = V0 + x * V1
            y = V[m] * M([[(z + j * V2).det()] for j in range(m + 1)], p)
            vals.append(P([int(v) for v in y.entries()], p))
        smooth(vals, m, V, p)
        curves.append((m, vals))

    for R in data["tests"]:
        d = R["level"]
        if not d:
            continue
        i = R["index"]
        K = [table[i]["channels"][str(j)] for j in (0, 3, 5, 7)][: d + 1]
        a, b = mix(inputs[i], H, X, K, p)
        polynomial(a)
        polynomial(a if d == 1 else b, 1)
    J = [P([1], p) for f in curves]
    pairs = Counter()
    for k, (m, u) in enumerate(curves):
        for j in range(k):
            h, v = curves[j]
            vals = M([[u[x].resultant(v[x])] for x in range(m * h + 1)], p)
            w = P((V[m * h] * vals).entries(), p)
            assert w.degree() == m * h
            J[k] *= w
            J[j] *= w
            pairs[m * h] += 1
    for v in J:
        assert v.gcd(v.derivative()).degree() == 0
    return dict(
        curves=len(curves),
        pair_degrees=sorted(pairs.items()),
        degrees=sum(v.degree() for v in J) // 2,
    )


def verify(data, archive=None):
    p = data["reserve"]
    assert p == 2147483647 and prime(p)
    H = data["support"]
    assert len(H) == len(set(H)) == 10
    X = [[int(x, 16) for x in row] for row in data["matrix"]]
    assert len(X) == 8 and all(len(row) == len(H) for row in X)
    table = json.loads((HOME.parent / "kernels.json").read_bytes())
    inputs = records(archive)
    indices = [r["index"] for r in table if any(map(Fraction, r["channels"].values()))]
    if not archive:
        assert (
            len(indices) == 533 and sorted(r["index"] for r in data["tests"]) == indices
        )
    pencils = {}
    local = Counter()
    sizes = Counter()
    seen = {p}
    digest = sha256()
    for test in data["tests"]:
        i = test["index"]
        d = test["level"]
        g = table[i]
        T = inputs[i]
        assert g["index"] == i and len(T) == 16
        assert g["classification"] in (["SP", "B"] if not d else ["R" + str(d)])
        K = [g["channels"][str(j)] for j in (0, 3, 5, 7)]
        assert not any(map(Fraction, K[d + 1 :]))
        K = K[: d + 1]
        assert all(
            len(row) == 3
            and all(len(v) > d and not any(map(Fraction, v[d + 1 :])) for v in row)
            for row in T
        )
        sizes[d] += 1
        # Check direct pointwise decoding, omitting vertex 0.
        B = [
            [int(a == j) - int(b == j) for a, b in g["original_edges"]]
            + g["full_balanced_sources"][j]
            for j in range(1, 12)
        ]
        Z = [
            [row[H.index(j)] % p if j in H else 0 for j in range(16)] + [0] * 3
            for row in X
        ]
        det = int(M(B + Z, p).det())
        assert det
        raw, quot = mix(T, H, X, K, p)
        algebraic = [det, symbol(raw, p)]
        if d:
            algebraic.append(symbol(quot, p))
        rational = []
        assert len(test["primes"]) == [0, 1, 1, 2][d]
        for k, q in enumerate(test["primes"], 3):
            assert q not in seen and prime(q)
            seen.add(q)
            R, W = mix(T, H, X, K, q)
            if k == 4:
                pencils[i] = quartic(T, H, X, R, q)
            for with_bare in [False, True]:
                m = d + 1 - int(with_bare)
                if k != max(m, 3) or m < 2:
                    continue
                f = field(W if with_bare else R, q, k)
                local[d, int(with_bare), k, f[0]] += 1
                rational.append([q, *f])
        digest.update(json.dumps([i, algebraic, rational]).encode())
    assert [sizes[j] for j in range(4)] == data["counts"]
    output = dict(
        counts=data["counts"],
        operators=[[list(a), b] for a, b in sorted(local.items())],
        pencils=pencils,
        fields=spectrum(data, table, inputs, pencils),
        geometry=universal_curves(data, table, inputs),
        sha256=digest.hexdigest(),
    )
    return output


if __name__ == "__main__":
    a = ArgumentParser()
    a.add_argument("--data", type=Path, default=HOME / "universal_norm.json")
    a.add_argument("--archive", type=Path)
    args = a.parse_args()
    print(
        json.dumps(verify(json.loads(args.data.read_bytes()), args.archive), indent=2)
    )
