"""First labels on 81, 87, 112. Rank tests and splitting groups of the binary sections."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import lcm
from flint import fmpq_poly as P, fmpz_poly as Z, nmod_mat
import json

from one_square import g, m, Matrix
from pair_orbits import powers, prime, full

indices = (81, 87, 112)


@lru_cache(None)
def read(i):
    doc = g.load(i)
    Y = [[g.vector(r) for r in e] for e in doc["currents"]]
    K = g.vector(doc["bare"])
    assert K[0] and K[3:] == [0, 0] and all(not any(r[3:]) for e in Y for r in e[1:])
    c = [e[0][4] for e in Y]
    ratio = next(e[0][3] / e[0][4] for e in Y if e[0][4])
    assert all(e[0][3] == e[0][4] * ratio for e in Y)
    return K[:3], Y, c, ratio


def low_control(i):
    d = g.load(i)
    _, Y, c, r = read(i)
    (X,) = g.pencil(d)
    labels = (0, 1, 3, 7)
    assert not any(c[j] for j in labels)
    forms = [
        (X[j][0] * X[k][1] - X[j][1] * X[k][0]).to_dict()
        for j, k in combinations(labels, 2)
    ]
    keys = sorted(set().union(*forms))
    assert len(keys) == 6
    z = Matrix([[h.get(k, 0) for k in keys] for h in forms]).det()
    assert z
    return dict(
        index=i,
        high=[j for j, v in enumerate(c) if v],
        ratio=str(r),
        low_det=str(z),
        signs=[d["checks"]["signs"].count(s) for s in [1, -1, 0]],
        terms=[
            sum(r[k] for r in d["integrals"]) for k in ["scalar_terms", "plane_rows"]
        ],
    )


def cross(K, L):
    return [
        K[(j + 1) % 3] * L[(j + 2) % 3] - K[(j + 2) % 3] * L[(j + 1) % 3]
        for j in range(3)
    ]


def det(u, v, w):
    return sum(a * b for a, b in zip(u, cross(v, w)))


def columns(i, t, S):
    _, Y, c, _ = read(i)
    a, b, d = zip(*[[sum(x * y for x, y in zip(t, v)) for v in Y[e]] for e in S])
    return a, b, d, [c[e] for e in S]


def system(t, S):
    F, D, R = [], [], []
    for i in indices:
        a, b, d, c = columns(i, t, S)
        F.append(det(a, b, d))
        D.append(det(c, b, d))
        R.append(read(i)[3])
    M = sum(
        F[i] * D[(i + 1) % 3] * D[(i + 2) % 3] * (R[(i + 1) % 3] - R[(i + 2) % 3])
        for i in range(3)
    )
    return F, D, M


def solvable(t, S):
    F, D, M = system(t, S)
    return not M and all(d or not f for d, f in zip(D, F))


def primitive(p):
    den = lcm(*(int(z.q) for z in p))
    z = Z([int(a * den) for a in p])
    z //= z.content()
    return z if z[z.degree()] > 0 else -z


def section(K, S):
    l, n = cross(K, [1, 0, 0]), cross(K, [0, 1, 0])
    assert any(cross(l, n))
    line = [P([u, v]) for u, v in zip(l, n)]
    F, D, M = system(line, S)
    if solvable(n, S):
        return "rational", None
    f = M
    for a, b in zip(F, D):
        if not b:
            f = f.gcd(a)
    if not f:
        return "rational", None
    f //= f.gcd(f.derivative())
    for a, b in zip(F, D):
        w = f.gcd(b)
        f //= w // w.gcd(a)
    if f.degree() <= 0:
        return "empty", None
    z = primitive(f)
    if any(h.degree() == 1 for h, e in z.factor()[1]):
        return "rational", None
    assert M.degree() == 7 and f.degree() == 7 and all(D)
    return tuple(map(int, z)), line


def charge(i, t, S):
    a, b, d, c = columns(i, t, S)
    return det(c, b, d), -det(c, a, d), -det(c, b, a)


def same(u, v):
    assert u[0] and v[0]
    return all(u[0] * v[j] == u[j] * v[0] for j in (1, 2))


def smooth(M):
    keys = {v: j for j, v in enumerate(powers(3, 16))}
    rows = []
    for i in range(3):
        h = M.derivative(i)
        terms = [
            (
                tuple(j for j, a in enumerate(k) for _ in range(a)),
                int(v.p) * pow(int(v.q), -1, prime) % prime,
            )
            for k, v in h.to_dict().items()
        ]
        for t in powers(3, 10):
            c = [0] * len(keys)
            for J, v in terms:
                c[keys[tuple(sorted(t + J))]] = v
            rows.append(c)
    assert nmod_mat(rows, prime).rank() == len(keys) == 153
    f = M.to_dict()
    a = f[min(f)]
    return tuple((k, str(v / a)) for k, v in sorted(f.items()))


def run():
    keys = [low_control(i) for i in indices]
    K = [read(i)[0] for i in indices]
    assert Matrix(K).det() and len({k["ratio"] for k in keys}) == 3
    # Three low readings suffice jointly. Test all degree-seven multiples.
    A = full([[[v[:3] for v in read(i)[1][j]] for j in (0, 1, 3)] for i in indices], 7)
    markers = sorted(set.intersection(*(set(k["high"]) for k in keys)))
    assert markers == [10, 11, 15]
    two = [cross(u, v) for u, v in combinations(K, 2)]
    assert all(not solvable(t, (0, 1, 10)) for t in two)
    candidates = [[1, 2, 3]] + [cross(k, [2, 3, 5]) for k in K] + two
    line = [P([2, 3]), P([3, 5]), P([5, 11])]
    absent = {i: [] for i in indices}
    counts = Counter()
    good = []
    curves = set()
    group = {}
    known = {}
    for S in combinations(range(16), 3):
        if any(not any(read(i)[2][j] for j in S) for i in indices):
            counts["missing"] += 1
            continue
        j = next((j for j, t in enumerate(candidates) if solvable(t, S)), None)
        if j is None:
            F, D, M = system(line, S)
            assert M.degree() == 7 and M.gcd(D[0] * D[1] * D[2]).degree() == 0
            good.append(S)
            curves.add(smooth(system((m.s, m.x, m.y), S)[2]))
        else:
            counts[str(j)] += 1
        for i, k in zip(indices, K):
            key, h = section(k, S)
            if key == "empty":
                absent[i].append(S)
            assert (j is None) == (h is not None)
            if h is None:
                continue
            C = [charge(a, h, S) for a in indices]
            assert all(not same(u, v) for u, v in combinations(C, 2))
            assert all(
                any((f // d).degree() > 0 or f % d for f in (r, s)) for d, r, s in C
            )
            ref = known.setdefault(key, C)
            assert all(same(u, v) for u, v in zip(C, ref))
            group.setdefault(key, []).append((i, S))
    assert len(good) == 198 and (0, 1, 10) in good
    assert absent == {81: [], 87: [], 112: [(4, 6, k) for k in markers]}
    discs = []
    receipt = []
    for key, tests in group.items():
        f = Z(list(key))
        discs.append(int(f.discriminant()))
        receipt.append(
            dict(
                tests=tests,
                real=g.sturm(f),
                cycles=g.classify(f),
                sha256=m.digest(list(map(str, key))),
            )
        )
    assert len(receipt) == 499
    return dict(
        graphs=keys,
        low_rank=A,
        high=markers,
        no_bare=counts,
        one_bare=absent,
        good=good,
        curves=len(curves),
        prime=prime,
        sizes=sorted(Counter(len(r["tests"]) for r in receipt).items()),
        real=sorted(Counter(r["real"] for r in receipt).items()),
        sign_primes=g.products(discs),
        classes=receipt,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
