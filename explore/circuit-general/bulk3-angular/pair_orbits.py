"""Shared labels, independent source directions and degree-nine pair failures."""

from collections import Counter
from itertools import combinations
from math import factorial, lcm
from functools import lru_cache
from argparse import ArgumentParser
from pathlib import Path
from flint import fmpz_poly as Z, nmod_poly, nmod_mat, nmod_mpoly_ctx
from sympy import primerange
import json

from one_square import g, m, chart
from pair_148_171 import dual
from pair_path import components

labels = (0, 1, 3, 7, 11, 5)
prime = 1000000007
origin = Path(__file__).resolve().parent
standard = tuple(json.loads((origin / "direct_fifteen.json").read_bytes())["indices"])


def coefficients(h):
    """Coefficients in z at (x,1,z), clearing one denominator."""
    d = h.to_dict()
    k = lcm(*(int(c.q) for c in d.values()))
    f = {i: int(v * k) for i, v in d.items()}
    assert f.get((0, 0, 3))
    return [Z([f.get((a, 3 - a - b, b), 0) for a in range(4 - b)]) for b in range(4)]


def resultant(f, h):
    x, y = coefficients(f), coefficients(h)
    V = [Z([a(j) for a in x]).resultant(Z([b(j) for b in y])) for j in range(10)]
    W = Z([1])
    T = Z()
    for i in range(10):
        assert V[0] % factorial(i) == 0
        T += (V[0] // factorial(i)) * W
        W *= Z([-i, 1])
        V = [b - a for a, b in zip(V, V[1:])]
    assert T.degree() == 9
    T = T // T.content()
    return T if T[9] > 0 else -T


def cycles(F):
    result = {}
    for p in primerange(11, 2000):
        f = nmod_poly(list(F), p)
        if f.degree() != 9:
            continue
        t = sorted(v.degree() for v, e in f.factor()[1])
        if sum(t) != 9:
            continue
        if t == [9]:
            result.setdefault("transitive", p)
        if t == [1, 8]:
            result.setdefault("stabilizer", p)
        if [i for i in t if i % 2 == 0] == [2]:
            result.setdefault("swap", [p, t])
        if len(result) == 3:
            return result
    raise ArithmeticError("missing factor pattern")


@lru_cache(None)
def powers(n, d):
    if d == 0:
        return [()]
    if d == 1:
        return [(j,) for j in range(n)]
    return [e + (j,) for e in powers(n, d - 1) for j in range(e[-1], n)]


def full(rows, degree=4):
    """Test spanning by monomial multiples of the maximal minors."""
    n = len(rows[0][0][0])
    C = nmod_mpoly_ctx.get(tuple("abcde"[:n]), prime)

    def form(v):
        return sum(
            x * (int(y.p) * pow(int(y.q), -1, prime) % prime)
            for x, y in zip(C.gens(), v)
        )

    def minor(a, b, c):
        return sum(
            a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
            for i in range(3)
        )

    keys = powers(n, degree)
    ids = {k: j for j, k in enumerate(keys)}
    A = []
    for block in rows:
        for t in combinations([[form(v) for v in V] for V in block], 3):
            values = [
                (tuple(i for i, b in enumerate(k) for _ in range(b)), int(v))
                for k, v in minor(*t).to_dict().items()
            ]
            for e in powers(n, degree - 3):
                r = [0] * len(keys)
                for k, v in values:
                    r[ids[tuple(sorted(k + e))]] = v
                A.append(r)
    assert nmod_mat(A, prime).rank() == len(keys)
    return len(keys)


def run(extra):
    ids = sorted(standard + tuple(extra))
    data = {i: g.load(i) for i in ids}
    # Incidence alone gives a lower bound on the padded size.
    padded = [
        t for t in combinations(range(16), 8) if all(components(i, t) for i in ids)
    ]
    assert padded and all(
        any(not components(i, t) for i in ids) for t in combinations(range(16), 7)
    )
    discs = []
    for i in ids:
        chart(i, discs)
    pairs = []
    powers3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for key in combinations(ids, 2):
        docs = [data[i] for i in key]
        X, Y = g.pencil(*docs)
        cubic = [m.cofactor(dual([U[i] for i in labels[:3]])) for U in (X, Y)]
        F = resultant(*cubic)
        profiles = cycles(F)
        discs.append(int(F.discriminant()))
        raw = [[[g.vector(a) for a in d["currents"][i]] for i in labels] for d in docs]
        dual_rows = [
            [[[v(*w) for v in U[i]] for w in powers3] for i in range(16)]
            for U in (X, Y)
        ]
        ranks = []
        for j in (0, 1):
            R, S = raw[j], raw[1 - j]
            K = g.vector(docs[j]["bare"])
            one = [
                [
                    [[z - v[0] * w / K[0] for z, w in zip(v[1:], K[1:])] for v in edge]
                    for edge in block
                ]
                for block in (R, S)
            ]
            A, B = ([U[i] for i in labels] for U in [dual_rows[j], dual_rows[1 - j]])
            ranks.append(
                dict(
                    neither=[full([R[:a], S[:b]], 5) for a, b in ((6, 3), (5, 4))],
                    first=[
                        full([one[1][:b], one[0][:a]], d)
                        for a, b, d in ((0, 6, 3), (3, 5, 5), (4, 4, 5), (5, 3, 5))
                    ],
                    both=[full([A[:5]], 3), full([A[:4], B[:3]], 5)],
                )
            )
        checks = [full([[U[i] for i in t] for U in dual_rows]) for t in padded]
        pairs.append(
            dict(
                pair=key,
                sha256=m.digest(list(map(str, F))),
                real=g.sturm(F),
                profiles=profiles,
                ranks=ranks,
                checks=checks,
            )
        )
    return dict(
        indices=ids,
        labels=labels,
        prime=prime,
        padded=padded,
        discriminant_primes=g.products(discs),
        real_counts=sorted(Counter(e["real"] for e in pairs).items()),
        pairs=pairs,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("extra", nargs="*", type=int)
    print(json.dumps(run(p.parse_args().extra), indent=1))
