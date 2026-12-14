"""A quintic norm modulo two for each five-graph subset."""

from importlib import import_module
from itertools import combinations, permutations
from fractions import Fraction
from pathlib import Path
from math import gcd, lcm
from collections import Counter
import json
from hashlib import sha256
from flint import nmod_mat

fields = import_module("2026-12-13-z5-side-fields")

table = import_module("2026-12-13-z5-side-rank")
labels = (0, 1, 3, 5, 7, 13, 14, 15)
graphs = (82, 83, 84, 94, 95, 96, 144, 170, 185)


def reduced(source, weights, exponents, operations):
    assert len(weights) == len(labels) and all(type(z) is int for z in weights)
    mixed = [
        [
            Fraction(2) ** h * sum(c * source[j][t][k] for j, c in zip(labels, weights))
            for k, h in enumerate(exponents)
        ]
        for t in range(3)
    ]
    for i, j, s in operations:
        assert 0 <= i < 5 and 0 <= j < 5 and i != j and s in (-1, 1)
        for row in mixed:
            row[i] += s * row[j] / 2
    D = lcm(*(z.denominator for row in mixed for z in row))
    G = gcd(*(int(z * D) for row in mixed for z in row))
    assert G
    return [[(int(z * D) // G) for z in row] for row in mixed]


def determinant(rows):
    # Encode x^(5-i-j) y^i z^j by bit i+6j.
    total = 0
    for perm in permutations(range(5)):
        value = 1
        for r, j in zip(rows, perm):
            value = (
                (r[0][j] & 1) * value
                ^ ((r[1][j] & 1) * value << 1)
                ^ ((r[2][j] & 1) * value << 6)
            )
        total ^= value
    return total


def multiply(a, b):
    # Polynomial multiplication and reduction modulo T^5+T^2+1.
    z = 0
    for i in range(5):
        if b >> i & 1:
            z ^= a << i
    for i in range(8, 4, -1):
        if z >> i & 1:
            z ^= 37 << (i - 5)
    return z


def norms():
    assert all(any(multiply(a, b) == 1 for b in range(1, 32)) for a in range(1, 32))
    out = Counter()
    for a, b in permutations(range(2, 32), 2):
        if b == a ^ 1:
            continue
        h = {0: 1}
        for _ in range(5):
            fresh = Counter()
            for t, c in h.items():
                fresh[t] ^= c
                fresh[t + 1] ^= multiply(c, a)
                fresh[t + 6] ^= multiply(c, b)
            h = fresh
            a, b = multiply(a, a), multiply(b, b)
        assert set(h.values()) <= {0, 1}
        out[sum(v << i for i, v in h.items())] += 1
    assert len(out) == 168 and set(out.values()) == {5}
    return set(out)


def smooth(coefficients):
    monomials = list(table.points(3, 10))
    rows = []
    p = 1000000007
    for i in range(3):
        for alpha in table.points(3, 6):
            v = [0] * len(monomials)
            for w, z in zip(fields.U, coefficients):
                if w[i]:
                    e = tuple(
                        a + b - int(j == i) for j, (a, b) in enumerate(zip(w, alpha))
                    )
                    v[monomials.index(e)] = int(w[i] * z) % p
            rows.append(v)
    return nmod_mat(rows, p).rank() == 66


def permutation(F):
    for p in range(11, 2000, 2):
        if fields.fmpz(p).is_prime() and F[5] % p:
            terms = fields.nmod_poly([int(z % p) for z in F], p).factor()[1]
            if any(e != 1 for f, e in terms):
                continue
            profile = sorted(f.degree() for f, e in terms)
            if profile in ([2, 3], [1, 1, 1, 2]):
                return (p, profile)
    raise AssertionError("missing transposition")


def replay(document, indices=graphs):
    data = {i: table.tensor(i, Fraction) for i in indices}
    assert document["graphs"] == list(indices) and document["labels"] == list(labels)
    forms = norms()
    used = set()
    bound = 0
    tests = []
    disc = []
    h = sha256()
    for S, (exponents, operations, mixtures) in zip(
        combinations(indices, 5), document["samples"], strict=True
    ):
        assert (
            len(exponents) == 5
            and all(type(h) is int for h in exponents)
            and len(mixtures) == 5
        )
        rows = [reduced(data[i], w, exponents, operations) for i, w in zip(S, mixtures)]
        form = determinant(rows)
        assert form in forms
        used.add(form)
        coeff = fields.form(
            [fields.values([[fields.Q(a) for a in x] for x in v]) for v in rows]
        )
        assert (
            sum((int(z) & 1) << (j + 6 * k) for z, (i, j, k) in zip(coeff, fields.U))
            == form
        )
        assert smooth(coeff), S
        F = fields.fmpz_poly(
            [int(coeff[fields.U.index((i, 5 - i, 0))]) for i in range(6)]
        )
        h.update((json.dumps([S, coeff]) + "\n").encode())
        disc.append(F.discriminant())
        tests.append([fields.real(F), *permutation(F)])
        bound = max(bound, max(abs(v) for w in mixtures for v in w))
    return dict(
        sets=len(document["samples"]),
        forms=len(used),
        max_coefficient=bound,
        polynomials=h.hexdigest(),
        real=sum(t[0] for t in tests),
        private=fields.private(disc),
        tests=tests,
    )


if __name__ == "__main__":
    doc = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    tests = replay(doc)
    assert json.loads(json.dumps(tests)) == doc["results"]
    print(tests["sets"], tests["polynomials"])
