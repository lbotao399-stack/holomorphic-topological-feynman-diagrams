"""First extension degrees for a common set of original edge labels."""

from collections import Counter
from itertools import combinations
from level_one import private_factors
from sympy import primerange
import json

from flint import fmpz_poly, nmod_poly
from raw_seven import (
    HERE,
    RESERVE,
    Q,
    Z,
    digest,
    cases,
    independent,
    coefficient_rows,
    residues,
    ranker,
    primitive,
    minors,
    algebra,
)

FIVE = (0, 1, 6, 8, 9)
SIX = ((2, 3, 6, 7, 9, 10), (2, 6, 7, 8, 9, 10))


def topology(table, size):
    pool = list(combinations(range(16), size))
    trace = []
    for g in reversed(table):
        if not any(map(Q, g["channels"].values())):
            continue
        d = dict(SP=0, B=0, R1=1, R2=2, R3=3)[g["classification"]]
        if not d or (size == 5 and d != 3):
            continue
        D = [
            [int(x == i) - int(y == i) for x, y in g["original_edges"]]
            for i in range(11)
        ]
        C, r = Z(D).nullspace()
        H, h = Z([a + b for a, b in zip(D, g["full_balanced_sources"])]).nullspace()
        assert (r, h) == (5, 8)
        X, Y = C.tolist(), H.tolist()
        keep = [
            S
            for S in pool
            if Z([X[e] for e in S]).rank() >= d + 2
            and Z([Y[e] for e in S]).rank() >= min(5, d + 3)
        ]
        if len(keep) < len(pool):
            trace.append([g["index"], len(keep)])
        pool = keep
        if not pool:
            break
    assert pool == ([] if size == 5 else list(SIX))
    return trace


def frobenius(P):
    n = P.degree()
    primes = {}
    for p in primerange(2, 5000):
        q = nmod_poly([int(x % p) for x in P], p)
        D = sorted(h.degree() for h, e in q.factor()[1] if e == 1)
        if sum(D) != n:
            continue
        if D == [n]:
            primes.setdefault("full", int(p))
        if D == [1, n - 1]:
            primes.setdefault("long", int(p))
        if [i for i in D if not i % 2] == [2]:
            primes.setdefault("swap", int(p))
        if len(primes) == 3:
            break
    assert len(primes) == 3
    return dict(degree=n, hash=digest([hex(v) for v in P]), primes=primes)


def scheme(g, rec, d, T, discs):
    # Try a basis of all maximal minors first.
    i = g["index"]
    m = d + 1
    A = residues(rec, d, RESERVE)
    rows = [[v[k::m] for k in range(m)] for v in A]
    f = ranker(rows, RESERVE)
    for E in combinations(T, m + 2):
        value = f(E)
        if value:
            return [i, E, value], None
    # The remaining matrices have one more independent row than columns.
    assert d in (2, 3)
    _, M, _ = coefficient_rows(rec, g)
    X = [[v for row in zip(*r) for v in row] for r in M]
    E = independent(X, T)
    assert len(E) == m + 1
    # Substitute w_i = a + i b + i^2 c with i=1,2,3.
    V = [
        [
            sum((t + 1) ** j * v for t, v in enumerate(row[k::m]))
            for j in range(3)
            for k in range(m)
        ]
        for row in X
    ]
    F = [primitive(a) for a in minors([V[e] for e in E], m, m)]
    R = algebra(F, m)
    P = fmpz_poly(R["polynomial"])
    content, factors = P.factor()
    assert abs(content) == 1 and all(e == 1 for h, e in factors)
    degrees = sorted(h.degree() for h, e in factors)
    assert P.degree() == m * (m + 1) // 2 == sum(degrees)
    if T == FIVE:
        assert (d, degrees) in ((2, [6]), (3, [4, 6]), (3, [10]))
    else:
        assert (d, degrees) == (3, [10])
    factors.sort(key=lambda z: z[0].degree())
    discs.extend(h.discriminant() for h, e in factors)
    return None, dict(
        index=i,
        fields=[frobenius(h) for h, e in factors],
        basis=E,
        degree=degrees,
        real=R["real"],
        signs=R["trace_signs"],
        polynomial=digest([hex(v) for v in R["polynomial"]]),
    )


def selection(S, T):
    covered, remaining, discs = [], [], []
    for g, rec, d in S:
        u, v = scheme(g, rec, d, T, discs)
        if v:
            remaining.append(v)
        else:
            covered.append(u)
    counts = Counter(str(u["degree"]) for u in remaining)
    assert len(covered) + len(remaining) == len(S)
    assert counts["[4, 6]"] if T == FIVE else counts["[10]"]
    return dict(
        edges=T,
        fields=len(discs),
        private=digest([hex(v) for v in private_factors(discs)]),
        covered=len(covered),
        hash=digest(covered),
        counts=dict(sorted(counts.items())),
        total=sum(sum(r["degree"]) for r in remaining),
        real=sum(r["real"] for r in remaining),
        exceptions=remaining,
    )


def run(archive=None):
    table = json.loads((HERE.parent / "kernels.json").read_bytes())
    data = list(cases(archive))
    if not archive:
        assert len(data) == 533
    return dict(
        five=topology(table, 5),
        six=topology(table, 6),
        results=[selection(data, T) for T in (FIVE, *SIX)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
