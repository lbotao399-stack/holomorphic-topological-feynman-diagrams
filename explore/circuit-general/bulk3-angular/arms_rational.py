"""The 101 two-graph incidence cases with independent rational charges."""

from hashlib import sha256
import json
from flint import nmod_poly
from sympy import primerange
from arms import classes, read, M, nullspace
from pair_orbits import m, resultant


def basis(i, S, N):
    W = []
    for j in S:
        T = (M(read(i)[1][j]) * N.transpose()).tolist()
        R = sum(T, [])
        if M(W + [R]).rank() > len(W):
            W.append(R)
    assert len(W) <= 3
    return W


def block(W, v):
    return [[sum(z * t for z, t in zip(w[j : j + 3], v)) for j in (0, 3, 6)] for w in W]


def certify(S, g):
    N = M(nullspace([read(i)[0] for i in g]))
    assert N.nrows() == 3
    V = [basis(i, S, N) for i in g]
    for v in [(0, 1, 0), (0, 1, 1), (0, 199312155, 930628)]:
        if all(M(block(W, v)).rank() < 3 for W in V):
            return dict(edges=S, graphs=g, witness=v)
    assert all(len(W) == 3 for W in V)
    F = resultant(*(m.cofactor(block(W, (m.s, m.x, m.y))) for W in V))
    for p in primerange(11, 2000):
        t = nmod_poly(list(F), p)
        if t.degree() == 9 and [a.degree() for a, e in t.factor()[1]] == [9]:
            return dict(
                edges=S,
                graphs=g,
                prime=int(p),
                digest=sha256(str(F).encode()).hexdigest(),
            )
    raise AssertionError(S)


def run():
    candidates = classes(6)
    tests = [certify(S, g) for S, g in candidates.items() if len(g) == 2]
    passed = [T for T in tests if "prime" in T]
    universal = sum(len(g) >= 3 for g in candidates.values())
    assert (len(tests), len(passed), universal) == (101, 79, 62)
    return dict(tests=tests, successes=len(passed) + universal)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
