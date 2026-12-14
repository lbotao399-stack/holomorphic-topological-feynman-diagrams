"""Uniform first ranks on graph 181 from a single affine quadric."""

from itertools import combinations, product
from math import isqrt, gcd
from collections import Counter
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz
from pathlib import Path
from hashlib import sha256
import json

keys = ["1", "z3", "z5"]


def basis(doc):
    def row(x):
        assert set(x) <= set(keys)
        return [Q(str(x.get(k, 0))) for k in keys]

    K = row(doc["bare"])
    T = Matrix([[1, 0, 0], [0, 1, 1], [0, 1, -1]])
    E = [(T * Matrix([row(c) for c in e])).tolist() for e in doc["currents"]]
    for j, (x, y, z) in enumerate(E):
        B = Matrix([K, x, y])
        if B.det():
            break
    else:
        raise ValueError
    U = []
    inv = B.inv()
    for e in E:
        a, b, c = (Matrix(e) * inv).tolist()
        assert a[2] == b[1] == 0 and a[1] == b[2]
        U.append((a[0], b[0], c[0], a[1], c[1], c[2]))
    assert Matrix(U).rank() == 6
    return j, U


def rows(U):
    r, m = Matrix(U).rref()
    return tuple(tuple(v) for v in r.tolist()[:m])


def null(U):
    cols = [next(j for j, v in enumerate(a) if v) for a in U]
    for i in range(6):
        if i in cols:
            continue
        y = [Q(int(j == i)) for j in range(6)]
        for c, a in zip(cols, U):
            y[c] = -a[i]
        yield y


def quad(v):
    a, b, c, s, d, e = v
    return a * d + b * e - c * s


def types(U, conic):
    if len(U) < 3 or Matrix([r[3:] for r in U]).rank() < 3:
        return "none"
    if Matrix([r[:2] + r[3:4] for r in U]).rank() < 3:
        return "K"
    N = list(null(U))
    h = next((v for v in N if v[2]), None)
    if h is None:
        return "all"
    y = [[a / h[2] for a in h]]
    for v in N:
        if v is h:
            continue
        y.append([a - b * v[2] for a, b in zip(v, y[0])])
    A = Matrix(
        [
            [quad([a + b for a, b in zip(x, z)]) - quad(x) - quad(z) for z in y]
            for x in y
        ]
    )

    sig = []
    for i in range(len(y) - 1, 0, -1):
        p = A[i, i]
        if not p:
            if any(A[j, i] for j in range(i)):
                return "zero"
            continue
        sig.append(p)
        for j in range(i):
            for k in range(i):
                A[j, k] -= A[j, i] * A[i, k] / p
    c = A[0, 0]
    if not c:
        return "zero"
    if not sig:
        return "all"
    if all(c * v > 0 for v in sig):
        return "real"
    if any(
        (w := -c / v) >= 0 and isqrt(int(w.p) * int(w.q)) ** 2 == int(w.p) * int(w.q)
        for v in sig
    ):
        return "zero"
    if len(sig) == 1:
        return "rational"
    conic.append((c, *sig))
    return "conic"


def primes(n):
    table = [True] * (n + 1)
    for k in range(2, n + 1):
        if table[k]:
            yield k
            for j in range(k * k, n + 1, k):
                table[j] = False


def insoluble(v, p):
    def integral(x):
        x = int(x.p) * int(x.q)
        while x % (p * p) == 0:
            x //= p * p
        return x

    a, b, c = map(integral, v)
    if p == 2:
        return all(
            (a * x + b * y + c * z) % 16
            for x, y, z in product([0, 1, 4, 9], repeat=3)
            if (x | y | z) & 1
        )
    for u, v, w in [(a, b, c), (b, c, a), (c, a, b)]:
        if (u % p == 0) == (v % p == 0) != (w % p == 0):
            if u % p == 0:
                u //= p
                v //= p
            return pow(-u * v, (p - 1) // 2, p) == p - 1
    return False


def primitive(v):
    a = [int(x.p) * int(x.q) for x in v]
    while True:
        g = gcd(*a)
        if g > 1:
            a = [x // g for x in a]
        for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
            u = gcd(a[i], a[j])
            if u > 1:
                a[i] //= u
                a[j] //= u
                a[k] *= u
                break
        else:
            return tuple(a)


def certificate(v, cert):
    # Integral diagonal coefficients unique here for the fixed pivot order.
    M = primitive(v)
    if cert[0] == "Y":
        x = cert[1]
        assert len(x) == 3 and any(x) and sum(u * z * z for u, z in zip(M, x)) == 0
        return "zero"
    tag, i, d, G = cert
    assert tag == "N" and i in (0, 1, 2) and len(G) == 3
    assert all(g > 0 and t % (g * g) == 0 for t, g in zip(M, G))
    A = [t // (g * g) for t, g in zip(M, G)]
    a, b, c = A[i], A[(i + 1) % 3], A[(i + 2) % 3]
    assert d > 1 and d % 2 and a % d == 0 and gcd(d, a // d) == 1
    assert fmpz(-b * c).jacobi(d) == -1
    return "prime"


def separate(edges, T):
    f = list(range(12))
    for j, (a, b) in enumerate(edges):
        if j not in T:
            f = [f[a] if z == f[b] else z for z in f]
    return len(set(f[8:])) == 4


def solve(doc, edges):
    j, U = basis(doc)
    tests = {}
    counts = Counter()
    witnesses = []
    first = {}
    signed = sha256()
    extra = {
        tuple(t): c
        for t, c in json.loads(
            Path(__file__).with_name("directions181_conics.json").read_bytes()
        )
    }
    outcomes = Counter(c[0] for c in extra.values())
    assert outcomes == {"N": 38, "Y": 44}
    columns = (
        "bare",
        "complex",
        "real",
        "odd_degree",
        "padded",
    )
    # Three mixtures with determinant equal to the cube of the odd charge.
    T = []
    for i, r in enumerate(U):
        if Matrix([U[k] for k in T + [i]]).rank() > len(T):
            T.append(i)
        if len(T) == 6:
            break
    chosen = Matrix([U[i] for i in T])
    wanted = Matrix([[0, 0, 1, 1, 0, 0], [0, 1, 0, 0, 1, 0], [-1, 0, 0, 0, 0, 1]])
    W = wanted * chosen.inv()
    assert W * chosen == wanted
    for n in range(3, 17):
        for t in combinations(range(16), n):
            a = rows([U[i] for i in t])
            if a not in tests:
                conic = []
                r = types(a, conic)
                if r == "conic":
                    c = conic[0]
                    found = next((p for p in primes(2500) if insoluble(c, p)), None)
                    if found:
                        r = "prime"
                        witnesses.append([t, found])
                    else:
                        r = certificate(c, extra.pop(t))
                tests[a] = r
            r = tests[a]
            v = [
                r != "none",
                r == "all",
                r in ("all", "real"),
                r in ("all", "real", "rational", "prime"),
                r != "none" and separate(edges, t),
            ]
            for field, ok in zip(columns, v):
                if ok:
                    first.setdefault(field, t)
                    counts[n, field] += 1
            signed.update((str(t) + r + str(v[-1]) + "\n").encode())
    assert not extra
    return dict(
        conics=outcomes,
        basis=j,
        chart=T,
        mixtures=[[str(z) for z in a] for a in W.tolist()],
        classes=len(tests),
        columns=columns,
        counts=[[n] + [counts[n, k] for k in columns] for n in range(3, 17)],
        first=first,
        primes=witnesses,
        digest=signed.hexdigest(),
    )


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    data = json.loads((root / "current_181.json").read_bytes())
    edges = json.loads((root.parent / "fiveloop" / "enum_d3.json").read_bytes())[
        "bulk3"
    ][181]["edges"]
    print(json.dumps(solve(data, edges), indent=1))
