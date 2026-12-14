"""Common original labels for four independent charges, including all optional bare rows."""

from functools import lru_cache
from itertools import combinations
from collections import Counter
from math import factorial, lcm
import json
from sympy import primerange
from flint import nmod_poly, fmpz_poly as Z, fmpq_poly as P, nmod_mat, fmpq as Q
import direct_three as base
from direct_three import m, g, Matrix, det, cross
from pair_orbits import powers, prime

ids = base.indices + (169,)
h = (m.s, m.x, m.y)


@lru_cache(None)
def load(i):
    if i != 169:
        K, Y, c, r = base.read(i)
        return K, Y, c, (r, Q(1))
    doc = g.load(i)
    K = g.vector(doc["bare"])
    assert not any(K[3:])
    Y = [[g.vector(v) for v in r] for r in doc["currents"]]
    # a, b, c -> a+b+c, b, c
    for e in Y:
        for j in (1, 2):
            e[j] = [v - w for v, w in zip(e[j], e[0])]
        assert not any(e[1][3:] + e[2][3:])
    assert all(not e[0][4] for e in Y)
    return K[:3], Y, [e[0][3] for e in Y], (Q(1), Q(0))


def low_controls():
    K, Y, c, r = load(169)
    labels = [j for j, v in enumerate(c) if not v]
    D = g.load(169)
    (L,) = g.pencil(D)
    for t in combinations(labels, 4):
        forms = [
            (L[i][0] * L[j][1] - L[i][1] * L[j][0]).to_dict()
            for i, j in combinations(t, 2)
        ]
        keys = sorted(set().union(*forms))
        if (
            len(keys) == 6
            and Matrix([[v.get(k, 0) for k in keys] for v in forms]).det()
        ):
            break
    else:
        raise AssertionError
    return dict(
        index=169,
        high=[i for i, s in enumerate(c) if s],
        low=t,
        terms=[
            sum(d[k] for d in D["integrals"]) for k in ("scalar_terms", "plane_rows")
        ],
        signs=[D["checks"]["signs"].count(k) for k in [1, -1, 0]],
    )


def system(S, t=h):
    rows = []
    for i in ids:
        K, Y, c, r = load(i)
        A, B, C = zip(*[[sum(x * y for x, y in zip(t, v)) for v in Y[j]] for j in S])
        high = [c[j] for j in S]
        D = det(high, B, C)
        rows.append([det(A, B, C), D * r[0], D * r[1]])
    return rows


def normal(p):
    p = p // p.content()
    return p if p[p.degree()] > 0 else -p


def coeff(h):
    d = h.to_dict()
    n = h.total_degree()
    k = lcm(*(int(v.q) for v in d.values()))
    f = {t: int(v * k) for t, v in d.items()}
    c = [
        Z([f.get((i, n - i - j, j), 0) for i in range(n - j + 1)]) for j in range(n + 1)
    ]
    assert c[-1]
    return c


def resultant(A, B):
    # Eliminate z from the two forms in (x,1,z).
    a, b = coeff(A), coeff(B)
    n = (len(a) - 1) * (len(b) - 1)
    Y = [Z([f(i) for f in a]).resultant(Z([f(i) for f in b])) for i in range(n + 1)]
    out = Z()
    w = Z([1])
    for i in range(n + 1):
        assert Y[0] % factorial(i) == 0
        out += w * (Y[0] // factorial(i))
        w *= Z([-i, 1])
        Y = [y - x for x, y in zip(Y, Y[1:])]
    return normal(out)


def linear(S, t):
    U = system(S, t)
    return Matrix(U).rank() == Matrix([r[1:] for r in U]).rank()


def no_point(forms):
    k = 1 + sum(int(f.total_degree()) - 1 for f in forms)
    keys = {e: i for i, e in enumerate(powers(3, k))}
    rows = []
    for f in forms:
        v = [
            (
                tuple(i for i, j in enumerate(t) for _ in range(j)),
                int(a.p) * pow(int(a.q), -1, prime) % prime,
            )
            for t, a in f.to_dict().items()
        ]
        for t in powers(3, k - int(f.total_degree())):
            r = [0] * len(keys)
            for b, w in v:
                r[keys[tuple(sorted(t + b))]] = w
            rows.append(r)
    return nmod_mat(rows, prime).rank() == len(keys)


def real(F):
    # Count roots by exact variation on the two real half-lines.
    from math import comb

    n = F.degree()

    def roots(c):
        s = [x > 0 for x in c if x]
        v = sum(x != y for x, y in zip(s, s[1:]))
        if v < 2:
            return v

        # f(t) splits at t=1, first substitute 1+t, then also use its reciprocal version.
        def translate(b):
            return [
                sum(b[j] * comb(j, k) for j in range(k, n + 1)) for k in range(n + 1)
            ]

        b = translate(c)
        assert b[0]
        # Use the maps t -> 1/(1+2t) and t -> 1+2t.
        return roots([x << k for k, x in enumerate(b)]) + roots(
            [x << k for k, x in enumerate(translate(c[::-1]))]
        )

    return roots(list(F)) + roots([(-1) ** j * x for j, x in enumerate(F)])


def isolate(U):
    D = [v[2] if j < 3 else v[1] for j, v in enumerate(U)]
    vanish = [j for j, q in enumerate(D) if not q]
    if vanish:
        (k,) = vanish
        rest = [j for j in range(4) if j != k]
        F = U[k][0]
        assert all(no_point([F, D[i], D[j]]) for i, j in combinations(rest, 2))
        T = resultant(det(*(U[i] for i in rest)), F)
        assert T.degree() == 21 and not T.gcd(T.derivative()).degree()
        return T
    assert all(no_point(t) for t in combinations(D, 3))
    M = [det(*v) for v in combinations(U, 3)]
    L = [sum(w**i * f for i, f in enumerate(M)) for w in (1, 2, 3, 4)]
    A, B, C = [resultant(L[0], v) for v in L[1:]]
    assert A.degree() == 49 and not A.gcd(A.derivative()).degree()
    T = normal(A.gcd(B).gcd(C))
    assert T.degree() == 33
    return T


def cycles(f):
    hits = set()
    proof = []
    n = f.degree()
    for p in primerange(11, 10000):
        a = nmod_poly([int(z % p) for z in f], p)
        if a.degree() != n:
            continue
        ds = sorted(z.degree() for z, e in a.factor()[1])
        if sum(ds) != n:
            continue
        evidence = set()
        if ds == [n]:
            evidence.add("all")
        if ds == [1, n - 1]:
            evidence.add("long")
        if [d for d in ds if d % 2 == 0] == [2]:
            evidence.add("swap")
        if evidence - hits:
            proof.append([p, ds])
            hits.update(evidence)
        if len(hits) == 3:
            return proof
    raise ArithmeticError(n, hits)


def certificate(F):
    p = 100003
    assert F[F.degree()] % p
    return dict(
        degree=F.degree(),
        digest=m.digest(list(map(str, F))),
        sample=[int(x * pow(int(F[F.degree()]), -1, p) % p) for x in F],
        cycles=cycles(F),
        real=real(F),
    )


def scan():
    K = [load(i)[0] for i in ids]
    trials = (
        [[1, 2, 3]]
        + [cross(a, [2, 3, 5]) for a in K]
        + [cross(a, b) for a, b in combinations(K, 2)]
    )
    missing = []
    solved = []
    generic = []
    split = []
    fields = {}
    discs = {}
    for S in combinations(range(16), 3):
        if any(not any(load(i)[2][k] for k in S) for i in ids):
            missing.append(S)
            continue
        x = next((k for k, t in enumerate(trials) if linear(S, t)), None)
        if x is not None:
            solved.append((S, x))
            continue
        U = system(S)
        T = isolate(U)
        coeffs = []
        for F, power in T.factor()[1]:
            F = normal(F)
            assert power == 1
            key = m.digest(list(map(str, F)))
            if key not in fields:
                fields[key] = certificate(F)
                discs[key] = int(F.discriminant())
            coeffs.append(fields[key])
        coeffs.sort(key=lambda c: (c["degree"], c["digest"]))
        if len(coeffs) == 1:
            generic.append(dict(labels=S, **coeffs[0]))
        else:
            split.append(dict(labels=S, factors=coeffs))
    A = g.products(list(discs.values()))
    X = g.products(list(discs.values()) + previous())
    return dict(
        graph=low_controls(),
        missing=missing,
        rational=solved,
        generic=generic,
        split=split,
        distinct=sorted(Counter(f["degree"] for f in fields.values()).items()),
        signs=A,
        joint=X,
    )


def previous():
    from pathlib import Path

    data = json.loads(Path(base.__file__).with_name("direct_three.json").read_bytes())
    discs = []
    for e in data["classes"]:
        i, t = e["tests"][0]
        f = Z(list(base.section(load(i)[0], t)[0]))
        assert m.digest(list(map(str, f))) == e["sha256"]
        discs.append(int(f.discriminant()))
    assert len(discs) == 499
    return discs


def section(S, bare):
    # Report the first field with a failure, 0 for none.
    K = [load(i)[0] for i in bare]
    if len(K) == 2:
        return int(linear(S, cross(*K)))
    (k,) = K
    a, b = cross(k, [1, 0, 0]), cross(k, [0, 1, 0])
    assert any(cross(a, b))
    if linear(S, b):
        return 1
    U = system(S, [P([u, v]) for u, v in zip(a, b)])
    D = [w[1] if j == 3 else w[2] for j, w in enumerate(U)]
    common = P()
    for t in combinations(U, 3):
        common = common.gcd(det(*t))
    for d, r in zip(D, U):
        if not d:
            common = common.gcd(r[0])
    if not common:
        assert any(linear(S, [x + l * y for x, y in zip(a, b)]) for l in range(9))
        return 1
    first = 4
    for f, e in base.primitive(common).factor()[1]:
        if any(not d % P(f) and r[0] % P(f) for d, r in zip(D, U)):
            continue
        first = min(first, 1 if f.degree() == 1 else 2 if real(f) else 3)
    return first % 4


def profiles():
    K = [load(i)[0] for i in ids]
    assert all(Matrix(list(t)).det() for t in combinations(K, 3))
    assert [j for j in range(16) if all(load(i)[2][j] for i in ids)] == [15]
    result = []
    for k in (1, 2):
        for B in combinations(ids, k):
            rows = []
            for S in combinations(range(16), 3):
                if any(not any(load(i)[2][j] for j in S) for i in ids):
                    continue
                rows.append([S, section(S, B)])
            result.append(
                dict(
                    supplied=B,
                    counts=[sum(v == 0 or v > j for s, v in rows) for j in (1, 2, 3)],
                    first=next(s for s, v in rows if v == 0),
                    digest=m.digest(rows),
                )
            )
    return result


if __name__ == "__main__":
    doc = scan()
    doc["supplied"] = profiles()
    print(json.dumps(doc, indent=1))
