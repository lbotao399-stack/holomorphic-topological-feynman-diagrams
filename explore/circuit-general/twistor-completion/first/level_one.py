"""All first-current pencils across the 196 nonzero R1 cases."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json
from flint import fmpq as Q, fmpz, fmpz_mat as Z, fmpz_poly as Poly
from moments import inputs, complete
from readers import cubic, prime

HERE = Path(__file__).resolve().parent
TRIPLES = tuple(combinations(range(16), 3))


def digest(x):
    return sha256(json.dumps(x).encode()).hexdigest()


def load():
    table = json.loads((HERE.parent / "kernels.json").read_bytes())
    ids = [
        r["index"]
        for r in table
        if r["classification"] == "R1" and any(Q(v) for v in r["channels"].values())
    ]
    records = []
    for src in ["first", "wheel_r14", "wheels"]:
        for r in json.loads((HERE / (src + ".json")).read_bytes()):
            i = r["index"]
            if i not in ids:
                assert src == "wheels"
                continue
            assert r["weights"][:2] == [0, 3] if "weights" in r else src == "first"
            assert all(
                not Q(x) for row in r["all_currents"] for pair in row for x in pair[2:]
            )
            assert len(r["all_currents"]) == 16 and all(
                len(row) == 3 for row in r["all_currents"]
            )
            assert not any(map(Q, r["bare"][2:]))
            assert list(map(Q, r["bare"][:2])) == [
                Q(table[i]["channels"][str(w)]) for w in (0, 3)
            ]
            records.append(r)
    records.sort(key=lambda r: r["index"])
    assert [r["index"] for r in records] == ids and len(ids) == 196
    return records


def matrix(rec):
    raw = [[Q(x) for pair in row for x in pair[:2]] for row in rec["all_currents"]]
    d = lcm(*(int(x.q) for row in raw for x in row))
    return [[int(x * d) for x in row] for row in raw]


def disc(f):
    d, c, b, a = f
    return (
        b * b * c * c
        - 4 * a * c**3
        - 4 * b**3 * d
        - 27 * a * a * d * d
        + 18 * a * b * c * d
    )


def private_factors(D):
    """Remove every prime shared with a different discriminant."""

    def value(t):
        return t[0] if isinstance(t, tuple) else t

    def tree(V):
        if len(V) == 1:
            return V[0]
        m = len(V) // 2
        a = tree(V[:m])
        b = tree(V[m:])
        return (value(a) * value(b), a, b)

    def split(t, r):
        if isinstance(t, tuple):
            for a in t[1:]:
                yield from split(a, r % (value(a) ** 2))
        else:
            assert r % t == 0
            k = t
            g = k.gcd(r // t)
            while g > 1:
                k //= g
                g = k.gcd(g)
            assert not k.is_square()
            yield int(k)

    t = tree([abs(fmpz(d)) for d in D])
    return list(split(t, value(t)))


def spans(M, T):
    # Normalize the exterior cube of the three rows by one common scalar.
    minors = [
        int(Z([[M[i][j] for j in cols] for i in T]).det())
        for cols in combinations(range(6), 3)
    ]
    scale = gcd(*minors)
    if next(x for x in minors if x) < 0:
        scale = -scale
    return tuple(x // scale for x in minors)


def closed(F, S):
    L = [F[t] for t in combinations(S, 3) if F[t]]
    if not any(p[-1] for p in L):
        return False
    g = Poly(list(L[0]))
    for f in L[1:]:
        g = g.gcd(Poly(list(f)))
        if not g.degree():
            return True
    return False


def padded(rows, slots):
    data = inputs()
    choices = list(combinations(range(16), slots))
    counts = []
    for rec in rows:
        i = rec["index"]
        graph = complete.SeriesReduction(*data[i])
        C = list(map(list, zip(*graph.C)))
        assert all(x.denominator == 1 for row in graph.y0 for x in row)
        full = [v + list(map(int, y)) for v, y in zip(C, graph.y0)]
        M = matrix(rec)
        a, b = map(Q, rec["bare"][:2])
        d = lcm(int(a.q), int(b.q))
        a, b = int(a * d), int(b * d)
        R = [[b * u - a * v for u, v in zip(row[::2], row[1::2])] for row in M]

        def good(E):
            rank = Z([C[i] for i in E]).rank()
            return (
                rank >= 3
                and Z([full[i] for i in E]).rank() == rank + 3
                and Z([R[i] for i in E]).rank() == 3
            )

        small = [S for S in choices if good(S)]
        if len(small) < len(choices):
            counts.append((i, len(small)))
        choices = small
        if not choices:
            break
    return dict(sets=choices, elimination=counts)


def run(rows):
    irreducible = {}
    reducible = set()
    common = set(TRIPLES)
    fours = list(combinations(range(16), 4))
    entries = []
    fallback = 0
    counts = Counter()
    per_graph = []
    for rec in rows:
        i = rec["index"]
        M = matrix(rec)
        assert all(Z([row[::2], row[1::2]]).rank() == 2 for row in M)
        F = {}
        good = set()
        distinct = set()
        for T in TRIPLES:
            f = F[T] = tuple(cubic(M, T) or ())
            if not f or not f[0] or not f[-1] or f in reducible:
                continue
            if f not in irreducible:
                if not prime(f):
                    factors = Poly(list(f)).factor()[1]
                    if any(g.degree() == 1 for g, _ in factors):
                        reducible.add(f)
                        continue
                    assert len(factors) == 1 and factors[0][1] == 1
                    fallback += 1
                irreducible[f] = (i, T)
            else:
                j, U = irreducible[f]
                assert j == i and spans(M, T) == spans(M, U)
            good.add(T)
            distinct.add(f)
            entries.append((i, T, f))
            counts[f] += 1
        common.intersection_update(good)
        fours = [S for S in fours if closed(F, S)]
        per_graph.append((i, len(good), len(distinct)))
    D = [disc(f) for f in irreducible]
    assert len(set(D)) == len(D) and all(D)
    private = private_factors(D)
    eight = padded(rows, 8)
    nine = padded(rows, 9)
    assert not eight["sets"] and nine["sets"]
    nested = [
        (T, S, E)
        for E in nine["sets"]
        for S in combinations(E, 4)
        if S in fours
        for T in combinations(S, 3)
        if T in common
    ]
    return dict(
        graphs=per_graph,
        entries=len(entries),
        distinct=len(D),
        three_real=sum(d > 0 for d in D),
        multiplicity=dict(sorted(Counter(counts.values()).items())),
        fallback=fallback,
        entries_sha256=digest(entries),
        private_sha256=digest(private),
        private_min=min(private),
        rational=sorted(common),
        closed=fours,
        eight=eight,
        nine=nine,
        nested_count=len(nested),
        first_nested=nested[:1],
    )


if __name__ == "__main__":
    print(json.dumps(run(load()), indent=1))
