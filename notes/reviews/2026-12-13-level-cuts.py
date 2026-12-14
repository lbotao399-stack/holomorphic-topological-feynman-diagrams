"""Direct component and binary form tests on all 196 level-one cases."""

from importlib import import_module
from itertools import combinations
from fractions import Fraction
from math import lcm
import json
from flint import fmpz_mat as Z, fmpz_poly as Poly, nmod_mat

prior = import_module("2026-12-13-level-one")
labels = range(16)
prime = 2147483647


def disjoint(coeff):
    # Binary cubic times each binary quadratic monomial, in degree five.
    A = [[0] * k + list(p) + [0] * (2 - k) for p in coeff for k in range(3)]
    if nmod_mat([[v % prime for v in row] for row in A], prime).rank() == 6:
        return True
    return Z(A).rank() == 6


def cut(record, matrix, S):
    E = record["original_edges"]
    roots = list(range(12))
    for j, (a, b) in enumerate(E):
        if j not in S:
            roots = [roots[a] if k == roots[b] else k for k in roots]
    vertices = set(roots)
    if len(vertices) < 4 or len(S) + 1 - len(vertices) < 3:
        return False
    loads = record["full_balanced_sources"]
    mass = [
        [sum(loads[v][i] for v, j in enumerate(roots) if j == k) for i in range(3)]
        for k in vertices
    ]
    return Z(mass).rank() == 3 and Z([matrix[j] for j in S]).rank() == 3


def analyze():
    K = {
        r["index"]: r
        for r in json.loads((prior.root / "kernels.json").read_bytes())
        if r["classification"] == "R1"
        and r["core"] in ("K4", "W4", "W5")
        and any(Fraction(v) for v in r["channels"].values())
    }
    records = {
        r["index"]: r
        for f in ("first", "wheel_r14", "wheels")
        for r in json.loads((prior.root / "first" / (f + ".json")).read_bytes())
        if r["index"] in K
    }
    assert len(records) == len(K) == 196
    choices = {n: list(combinations(labels, n)) for n in (3, 4, 8, 9)}
    steps = []
    for i in sorted(K):
        d = records[i]
        rows = [prior.integer(v) for v in d["all_currents"]]
        edge = list(map(prior.four, rows))

        # Include zero constant or leading term as a potential common root.
        def cubic(T):
            a, b, c, e = [prior.det(*w) for w in zip(*(edge[j] for j in T))]
            return [2 * a, c - e - 2 * b, c + e - 2 * a, 2 * b]

        polys = {t: cubic(t) for t in combinations(labels, 3)}

        def irreducible(t):
            p = polys[t]
            if not p[0] or not p[-1]:
                return False
            return all(f.degree() == 3 for f, r in Poly(p).factor()[1])

        a, b = map(Fraction, d["bare"][:2])
        den = lcm(a.denominator, b.denominator)
        a, b = int(a * den), int(b * den)
        assert a or b
        off = [[b * u - a * v for u, v in zip(t[:3], t[3:])] for t in rows]
        before = list(map(len, choices.values()))
        choices[3] = [t for t in choices[3] if irreducible(t)]
        choices[4] = [
            t for t in choices[4] if disjoint([polys[h] for h in combinations(t, 3)])
        ]
        for n in (8, 9):
            choices[n] = [S for S in choices[n] if cut(K[i], off, S)]
        after = list(map(len, choices.values()))
        if before != after:
            steps.append([i, *after])
    triples, fours, _, large = map(set, choices.values())
    nested = sorted(
        (T, S, E)
        for E in large
        for S in combinations(E, 4)
        if S in fours
        for T in combinations(S, 3)
        if T in triples
    )
    return dict(
        sizes=list(choices),
        steps=steps,
        counts=list(map(len, choices.values())),
        digests=list(map(prior.digest, choices.values())),
        nested=len(nested),
        nested_sha256=prior.digest(nested),
        first=nested[:1],
    )


if __name__ == "__main__":
    print(json.dumps(analyze(), indent=1))
