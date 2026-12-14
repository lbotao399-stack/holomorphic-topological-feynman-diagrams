"""Joint readings on 148 and 171 for independently chosen balanced charges."""

from itertools import combinations
from collections import Counter
from hashlib import sha256
from math import lcm
import json
from flint import nmod_mat, fmpq_poly as P, fmpz_poly
from one_square import g, m, Matrix
from direct_means import degree
from pair_path import components
from directions181 import rows


def dual(W):
    X = (m.s, m.x, m.y)
    E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    return [[sum(p(*v) * z for p, z in zip(e, X)) for v in E] for e in W]


def macaulay(A, B, p):
    F = [m.cofactor(list(r)) for block in (A, B) for r in combinations(block, 3)]
    d = degree(7)
    ids = {r: j for j, r in enumerate(d)}
    table = []
    for f in F:
        if not f:
            continue
        cols = {k: int(t.p) * pow(int(t.q), -1, p) % p for k, t in f.to_dict().items()}
        for b in degree(4):
            w = [0] * len(d)
            for e, t in cols.items():
                w[ids[tuple(x + y for x, y in zip(b, e))]] = t
            table.append(w)
    return nmod_mat(table, p).rank() == len(d)


def certify(A, B):
    for p in (1009, 10007, 65537, 999983):
        try:
            if macaulay(A, B, p):
                return p
        except ValueError:
            pass
    raise ArithmeticError


def basis(V, t):
    out = []
    for i in t:
        if Matrix([V[j] for j in out + [i]]).rank() > len(out):
            out.append(i)
    return out


def substitute(f, L):
    E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    v = [L(*e) for e in E]
    i = next(k for k, t in enumerate(v) if t)
    j, k = [a for a in range(3) if a != i]
    u = [None] * 3
    u[i] = P([-v[j] / v[i], -v[k] / v[i]])
    u[j] = P([1])
    u[k] = P([0, 1])
    q = sum(
        (w * u[0] ** r * u[1] ** s * u[2] ** t for (r, s, t), w in f.to_dict().items()),
        P([]),
    )
    return q


def restrict(f, L):
    q = substitute(f, L)
    assert q.degree() == 3 and all(b.degree() == 3 for b, e in q.factor()[1])
    q = q / q[3]
    den = lcm(*(int(t.q) for t in q))
    return tuple(int(t * den) for t in q)


def run():
    X, Y = g.pencil(g.load(148), g.load(171))
    A, B = map(dual, (X, Y))
    V, W = [m.flats(Z)[2] for Z in (X, Y)]
    # On 171 after taking the two bare rows out, the determinant of
    # three rows 4,6,13 factors along the three indicated lines.
    L = [B[11][0] + B[11][1] - B[11][2], B[6][2], B[15][0] - B[15][1]]
    D = m.cofactor([B[i] for i in (4, 6, 13)])
    q, r = divmod(D, L[0] * L[1] * L[2])
    assert q and q.total_degree() == 0 and not r
    C = {}
    counts = Counter()
    entries = []
    code = sha256()
    cubes = set()
    assert Matrix(V).rank() == 5 and Matrix(W).rank() == 5
    first = None
    for n in range(17):
        for t in combinations(range(16), n):
            if not components(148, t) or not components(171, t):
                continue
            rank = n + 1 - components(148, t)
            assert rank >= 3
            counts[n, rank] += 1
            code.update(bytes(t) + bytes([18, rank]))
            assert Matrix([V[j] for j in t]).rank() == rank
            if rank == 5:
                continue
            flat = rows([V[i] for i in t]), rows([W[i] for i in t])
            if flat in C:
                continue
            C[flat] = t
            first_labels = basis(V, t)
            second_labels = basis(W, t)
            assert len(first_labels) == rank
            if rank == 3:
                assert len(rows([W[i] for i in (*t, 4, 6, 13)])) == len(second_labels)
                f = m.cofactor([A[i] for i in first_labels])
                data = [restrict(f, l) for l in L]
                cubes.update(data)
                # A line contributes exactly when all the selected 171 minors
                # vanish at the three conjugate zeros on the restricted cubic.
                test = [
                    m.cofactor([B[j] for j in labels])
                    for labels in combinations(second_labels, 3)
                ]
                active = [
                    all(not (substitute(h, l) % P(list(c))) for h in test)
                    for l, c in zip(L, data)
                ]
                assert active[0]
                entries.append(dict(labels=t, rank=3, cubics=data, active=active))
            else:
                p = certify([A[j] for j in first_labels], [B[j] for j in second_labels])
                entries.append(dict(labels=t, rank=4, prime=p))
                if first is None and n == 7:
                    for K in combinations(t, 4):
                        if Matrix([V[j] for j in K]).rank() < 4:
                            continue
                        try:
                            a = certify([A[j] for j in K], [B[j] for j in K])
                            first = dict(labels=K, prime=a, extends=t)
                            break
                        except ArithmeticError:
                            pass
    assert g.full(A) == 10 and first
    t = (2, 4, 13)
    assert Matrix([W[j] for j in t]).rank() == 3
    assert rows([V[i] for i in t]) == rows([V[i] for i in (2, 4, 6, 13, 14, 15)])
    assert rows([W[i] for i in t]) == rows([W[i] for i in (4, 6, 13)])
    classes = sorted(cubes)
    from pathlib import Path

    old = json.loads(Path(__file__).with_name("directions171.json").read_bytes())[
        "classes"
    ]
    discriminants = [int(fmpz_poly(list(c)).discriminant()) for c in classes]
    discriminants.extend(
        int(fmpz_poly(list(map(int, v["coefficients"]))).discriminant()) for v in old
    )
    primes = g.products(discriminants)
    for r in entries:
        if r["rank"] == 3:
            r["cubics"] = [classes.index(c) for c in r["cubics"]]
    return dict(
        triple=t,
        four=first,
        classes=list([str(x) for x in c] for c in classes),
        primes=primes,
        representatives=entries,
        counts=[[n, counts[n, 3], counts[n, 4], counts[n, 5]] for n in range(6, 17)],
        sha256=code.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
