"""Independent ternary incidence and binary resultant test for the 148/171 pair."""

from importlib import import_module
from itertools import combinations
from collections import Counter
from hashlib import sha256
from functools import lru_cache
from flint import (
    fmpq_mpoly_ctx as C,
    fmpq_mat as M,
    fmpq_poly as P,
    nmod_poly as F,
    nmod_mat as N,
    fmpz as Z,
    fmpz_poly as D,
)
import json

p = import_module("2026-12-14-z5-path")
U = C.get(("x", "y", "z")).gens()
prime = 1000000007


def base():
    A, B = map(p.read, (148, 171))
    W = M(
        [p.coeff(d["bare"]) for d in [A, B]]
        + [[int(i == j) for j in range(5)] for i in range(2, 5)]
    ).inv()
    for d in (A, B):
        rows = []
        for e in d["currents"]:
            R = M([p.coeff(c) for c in e]) * W
            rows.append([x for v in R.tolist() for x in v[2:]])
        T, r = M(rows).transpose().rref()
        assert r == 5
        T = T.tolist()[:5]
        piv = [next(i for i, z in enumerate(a) if z) for a in T]
        yield M(T).transpose().tolist(), M([rows[i] for i in piv])


def minors(R):
    L = [[sum(u * v for u, v in zip(a, U)) for a in M(3, 3, v).tolist()] for v in R]
    return [
        sum(
            a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - c[(i + 1) % 3] * b[(i + 2) % 3])
            for i in range(3)
        )
        for a, b, c in combinations(L, 3)
    ]


def cubic(t):
    f = t.to_dict()
    return [int(f.get((i, j, 3 - i - j), 0)) for i in range(4) for j in range(4 - i)]


def mod(t):
    return {
        u: int(a.p) * pow(int(a.q), -1, prime) % prime for u, a in t.to_dict().items()
    }


def full(C):
    A = [mod(f) for f in C]
    R = [
        [a.get((i, j, 3 - i - j), 0) for i in range(4) for j in range(4 - i)] for a in A
    ]
    return N(R, prime).rank()


@lru_cache(None)
def interpolator():
    return N([[pow(t, i, prime) for i in range(10)] for t in range(10)], prime).inv()


def resultant(C):
    # Eliminate z at x=t,y=1. Gcd of degree-nine Sylvester determinants.
    # Check that at least one resultant has full degree.
    def coefficients(f):
        d = mod(f)
        return [
            F([d.get((i, 3 - i - k, k), 0) for i in range(4 - k)], prime)
            for k in range(4)
        ]

    rows = list(map(coefficients, C))
    nums = [[F([int(s(t)) for s in v], prime) for t in range(10)] for v in rows]
    w = F([], prime)
    degree = 0
    for i, j in combinations(range(len(C)), 2):
        a, b = nums[i], nums[j]
        if max(a[0].degree(), b[0].degree()) < 3:
            continue
        if any(t.degree() != 3 for t in a + b):
            continue
        h = F(
            (
                interpolator() * N([[f.resultant(g)] for f, g in zip(a, b)], prime)
            ).entries(),
            prime,
        )
        degree = max(degree, h.degree())
        w = w.gcd(h)
        if degree == 9 and w.degree() == 0:
            return True
    return False


def restrict(f, l):
    r = [l.to_dict().get(tuple(int(k == j) for k in range(3)), 0) for j in range(3)]
    i = next(i for i, v in enumerate(r) if v)
    j, k = [d for d in range(3) if d != i]
    t = [None] * 3
    t[i] = P([-r[j] / r[i], -r[k] / r[i]])
    t[j] = P([1])
    t[k] = P([0, 1])
    return sum(
        (c * t[0] ** a * t[1] ** b * t[2] ** d for (a, b, d), c in f.to_dict().items()),
        P([]),
    )


def powers():
    doc = json.loads((p.d / "pair_148_171.json").read_bytes())
    old = json.loads((p.d / "directions171.json").read_bytes())
    h = [
        D([int(n) for n in v])
        for v in doc["classes"] + [r["coefficients"] for r in old["classes"]]
    ]
    C = doc["primes"]
    piv = {}
    for f in h:
        d = f.discriminant()
        k = 0
        for j, q in enumerate(C):
            assert Z(q).is_prime()
            r = pow(int(d), (q - 1) // 2, q)
            assert r in (1, q - 1)
            k += int(r != 1) << j
        while k and (n := k.bit_length()) in piv:
            k ^= piv[n]
        assert k
        piv[k.bit_length()] = k
    assert len(piv) == 23
    return doc, [P(f.coeffs()) / f[3] for f in h[:15]]


def run():
    doc, classes = powers()
    (R, A), (S, B) = base()
    c = Counter()
    packet = {}

    def label(I):
        return p.space([R[i] for i in I]), p.space([S[i] for i in I])

    def pull(w):
        a, b = w
        return minors((M(a) * A).tolist()), minors((M(b) * B).tolist())

    assert full(minors(A.tolist())) == 10
    h = sha256()
    for n in range(17):
        for I in combinations(range(16), n):
            if p.padded(171, I) and p.padded(148, I):
                a = p.space([R[i] for i in I])
                r = len(a)
                assert r >= 3
                c[n, r] += 1
                h.update(bytes(I) + bytes([18, r]))
                if r < 5:
                    packet.setdefault(label(I), I)
    assert doc["counts"] == [[n, c[n, 3], c[n, 4], c[n, 5]] for n in range(6, 17)]
    assert h.hexdigest() == doc["sha256"]
    assert list(packet.values()) == [tuple(z["labels"]) for z in doc["representatives"]]
    assert label(doc["triple"]) == label([2, 4, 6, 13, 14, 15])
    a, b = pull(label(doc["four"]["labels"]))
    assert resultant(a + b)
    poly = minors((M([S[i] for i in (4, 6, 13)]) * B).tolist())[0]
    _, f = poly.factor()
    assert len(f) == 3 and all(L.total_degree() == 1 and e == 1 for L, e in f)
    groups = []
    for W, I in packet.items():
        a, b = pull(W)
        if len(W[0]) == 4:
            assert resultant(a + b), I
        else:
            assert len(a) == 1 and p.space([*W[1], S[4], S[6], S[13]]) == W[1]
            test = next(
                row for row in doc["representatives"] if tuple(row["labels"]) == I
            )
            obs = []
            for L, e in f:
                g = restrict(a[0], L)
                assert g.degree() == 3 and [w.degree() for w, e in g.factor()[1]] == [3]
                k = classes.index(g / g[3])
                flag = all(not restrict(r, L) % g for r in b)
                obs.append((k, flag))
            assert sorted(obs) == sorted(zip(test["cubics"], test["active"]))
            groups.append(sorted(k for k, z in obs if z))
    assert set(k for x in groups for k in x) <= set(range(15))
    for n in range(16):
        hits = [
            u
            for u in combinations(range(15), n)
            if all(set(x) & set(u) for x in groups)
        ]
        if hits:
            break
    return dict(
        counts=doc["counts"],
        active=groups,
        minimal=n,
        count=len(hits),
        signs=23,
        full=1 + len(packet) - len(groups),
        prime=prime,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
