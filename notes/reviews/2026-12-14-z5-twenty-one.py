"""Extend the quotient and simplex checks to the enlarged family."""

from importlib import import_module
import json

m = import_module("2026-12-14-z5-pair-orbits")


def arithmetic(doc):
    decic = m.decic

    def single(A, K):
        if K != m.source(82)[1]:
            return decic(A, K)
        B = m.convert([K])
        T, k = m.M([(v * B).entries() for v in A]).transpose().rref()
        assert k == 5
        J = [next(i for i, a in enumerate(v) if a) for v in T.tolist()[:k]]
        F = m.alg(m.system([(A[i] * B).transpose() for i in J]), 4, 10)
        (line, a), (nonic, b) = sorted(F.factor()[1], key=lambda v: v[0].degree())
        assert a == b == 1 and line.degree() == 1 and nonic.degree() == 9
        return nonic, m.patterns(nonic)

    m.decic = single
    try:
        return m.spectrum(doc)
    finally:
        m.decic = decic


def quintics():
    """Evaluate on a simplex, avoiding univariate algebra and implicit fields."""
    from itertools import combinations
    from flint import nmod_mat as N

    e = m.p.z.e
    p = 65537

    def mod(a):
        return int(a.p) * pow(int(a.q), -1, p) % p

    tests = []
    papers = json.loads((m.p.d / "first_last.json").read_bytes())
    for record in papers["extra"]:
        doc = record["mean"]
        i = doc["index"]
        data = json.loads((m.p.d / f"current_{i}.json").read_bytes())

        def row(v):
            return [mod(x) for x in e.u.vector(v)]

        J = row(data["bare"])
        assert J[0]

        def trim(v):
            a = row(v)
            return [(a[j] * J[0] - a[0] * J[j]) % p for j in range(1, 5)]

        A = [[trim(w) for w in data["currents"][j]] for j in doc["edges"]]
        vals = []
        for t in range(6):
            for s in range(6 - t):
                x = [[(a + t * b + s * c) % p for a, b, c in zip(*v)] for v in A]
                y = [int(N(x[:j] + x[j + 1 :], p).det()) for j in range(5)]
                z = [
                    int(N([r[:3] for r in sub], p).det()) for sub in combinations(x, 3)
                ]
                vals.append([h * b % p for h in (1, t, s) for b in y] + z)
        U = N([r[:15] for r in vals], p)
        G = N(vals, p)
        assert U.rank() == 11 and G.rank() == 21
        assert N([sum(a, []) for a in A], p).rank() == 5
        assert N([list(zip(*a))[k] for a in A for k in range(4)], p).rank() == 3
        B = N([v for a in A for v in a], p)
        assert B.rank() == 4
        T = [
            int(j == doc["direct"][0]) - int(j == doc["direct"][1]) for j in (8, 9, 10)
        ]
        assert all(sum(x * y for x, y in zip(t, T)) % p == 0 for t in zip(*A[-1]))
        tests.append([i, B.rank(), U.rank(), G.rank()])
    return tests


if __name__ == "__main__":
    doc = json.loads((m.p.d / "pair_twenty_one.json").read_bytes())
    print(
        json.dumps(
            dict(spectra=arithmetic(doc), budget=m.count(doc), means=quintics()),
            indent=1,
        )
    )
