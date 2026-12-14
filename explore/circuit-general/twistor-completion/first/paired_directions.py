"""Two or three independent charge directions on the original 424 first tensors."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from importlib import import_module
from itertools import combinations, combinations_with_replacement
from math import lcm, isqrt
from pathlib import Path
from flint import fmpq as Q, fmpq_poly, fmpz_mat as Z, fmpz_poly, nmod_mat
import json, sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "notes/reviews"))
base = import_module("2026-12-13-cycle-fields")
PRIME = 1000000007
pairs = list(combinations(range(16), 2))
triples = list(combinations(range(16), 3))


def raw(d, r):
    R = [[[Q(a) for a in v[: r + 1]] for v in edge] for edge in d["all_currents"]]
    L = lcm(*(int(a.q) for z in R for v in z for a in v))
    return [[[int(a * L) for a in v] for v in z] for z in R]


def flattened(M):
    A = [sum(e, []) for e in M]

    def rank(S):
        return Z([A[j] for j in S]).rank()

    return rank


@cache
def expansion(n, k):
    p = list(combinations_with_replacement(range(n), k))
    squares = list(combinations_with_replacement(range(n), 2))
    maps = [
        [p.index(tuple(sorted(x + t))) for x in squares]
        for t in combinations_with_replacement(range(n), k - 2)
    ]
    return len(p), maps


def test(M):
    n = len(M[0][0])
    A = [[[x % PRIME for x in v] for v in edge] for edge in M]

    @cache
    def minors(i, j):
        a, b = A[i], A[j]

        def prod(h, k, s, t):
            return a[h][s] * b[k][t] - a[k][s] * b[h][t]

        return [
            [
                (prod(h, k, s, t) + (prod(h, k, t, s) if s != t else 0)) % PRIME
                for s, t in combinations_with_replacement(range(n), 2)
            ]
            for h, k in combinations(range(3), 2)
        ]

    def joint(S, degree=2):
        width, maps = expansion(n, degree)
        rows = []
        for pair in combinations(S, 2):
            for a in minors(*pair):
                for columns in maps:
                    w = [0] * width
                    for j, x in zip(columns, a):
                        w[j] = x
                    rows.append(w)
        return nmod_mat(rows, PRIME).rank() == width

    return joint


def singular(M):
    a, b = M
    D = [fmpq_poly(list(u)) for u in a]
    E = [fmpq_poly(list(u)) for u in b]
    gcd = fmpq_poly([])
    for i, j in combinations(range(3), 2):
        gcd = gcd.gcd(D[i] * E[j] - D[j] * E[i])
    assert gcd.degree() == 1
    return str(-gcd[0] / gcd[1])


def graph(d):
    i = d["index"]
    record = base.wheel.K[i]
    r = int(record["classification"][1])
    A = [[list(v) for v in zip(*T)] for T in base.rows(d, r, record["original_edges"])]
    B = raw(d, r)
    assert all(Z(w).rank() == r for w in A)
    assert all(Z(B[j] + B[k]).rank() == r + 1 for j, k in pairs)
    fa, fb = flattened(A), flattened(B)
    ca, cb = test(A), test(B)
    classes = {}
    cases = Counter()
    special = {}

    def cubic(M, T, rank):
        a, b = next((e, f) for e, f in combinations(T, 2) if rank((e, f)) == 2)
        mask = sum(1 << e for e in range(16) if rank((a, b, e)) == 2)
        if mask not in classes:
            poly = base.lev.cubic([base.lev.four(u + v) for u, v in zip(M[a], M[b])])
            if not poly:
                return False
            p = fmpz_poly(list(poly))
            D = int(p.discriminant())
            if not D or len(p.factor()[1]) != 1:
                return False
            assert D < 0 or isqrt(D) ** 2 != D
            classes[mask] = [(a, b), poly, D]
        return True

    good = []
    for a, b in pairs:
        if fa((a, b)) != 2:
            continue
        if r == 3:
            assert cubic(A, (a, b), fa)
        elif not ca((a, b)):
            assert r == 2 and i in (289, 305) and fa((a, b, 0, 1)) == 2
            special[a, b] = singular([A[a], A[b]])
            continue
        good.append((a, b))
    feasible = set(good)
    selected = [[], [], [], []]
    for T in triples:
        if not any(v in feasible for v in combinations(T, 2)):
            continue
        k = fa(T)
        if k == 3:
            # Three independent rows must also work together in R3.
            if r == 3:
                assert ca(T)
        assert k >= 2
        real = r < 3 or k == 3
        selected[0].append(T)
        if real:
            selected[1].append(T)
        t = fb(T)
        if t == 2 and r == 3:
            cases["two_into_four"] += 1
            continue
        if t == 2 and r == 2:
            if not cubic(B, T, fb):
                cases["raw_rational_root"] += 1
                continue
            selected[2].append(T)
            cases["raw_cubic"] += 1
            continue
        if r == 3 and k == 2:
            # The unique dependency modulo the bare vector supplies one
            # charge functional w. On its kernel two directions must suffice.
            V, n = Z([sum(A[j], []) for j in T]).transpose().nullspace()
            assert n == 1
            E = Z(
                [
                    [
                        sum(V[h, 0] * B[j][a][b] for h, j in enumerate(T))
                        for a in range(3)
                    ]
                    for b in range(r + 1)
                ]
            )
            U, n = E.nullspace()
            assert n == 2
            W = Z(
                [
                    [sum(U[a, h] * B[j][a][b] for a in range(3)) for b in range(r + 1)]
                    for j in T
                    for h in range(2)
                ]
            )
            if W.rank() != r + 1:
                cases["rational_plane"] += 1
                continue
            cases["bare_relation"] += 1
        else:
            assert cb(T, max(2, r)) or cb(T, 4), (i, T, r, k, t)
            cases["quadrics"] += 1
        selected[2].append(T)
        if real:
            selected[3].append(T)
    if r == 2 and i in (289, 305):
        assert len(special) == 11
        assert {
            (a, b) for a, b in pairs if fa((a, b)) == 2 and fa((a, b, 0, 1)) == 2
        } == set(special)
    else:
        assert not special
    return dict(
        index=i,
        level=r,
        pairs=good,
        triples=selected,
        cases=dict(sorted(cases.items())),
        special=[[e, x] for e, x in special.items()],
        cubics=list(classes.values()),
    )


def combine(records):
    shared = [None] * 5
    seen = set()
    C = Counter()
    fields = []
    proof = []
    exceptions = []
    for v in records:
        assert v["index"] not in seen
        seen.add(v["index"])
        for j, entries in enumerate((v["pairs"], *v["triples"])):
            choices = set(map(tuple, entries))
            if shared[j] is None:
                shared[j] = choices
            else:
                shared[j].intersection_update(choices)
        C.update(v["cases"])
        fields.extend(v["cubics"])
        proof.append(
            [
                v["index"],
                len(v["pairs"]),
                list(map(len, v["triples"])),
                len(v["cubics"]),
                base.digest(v),
            ]
        )
        if v["special"]:
            exceptions.append([v["index"], v["special"]])
    fn = base.outside([x[2] for x in fields], [])
    assert not fn["carried"]
    return dict(
        graphs=len(seen),
        pairs=sorted(shared[0]),
        triples={
            name: sorted(shared[j + 1])
            for j, name in enumerate(("with_Q", "with_C", "alone_Q", "alone_C"))
        },
        cases=dict(sorted(C.items())),
        special=exceptions,
        fields=len(fields),
        private=fn,
        digest=base.digest(proof),
        counts=proof,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    args = p.parse_args()
    print(json.dumps(combine(graph(d) for d in base.read(args.archive)), indent=1))
