"""Opposite pencil, degree-six resultant, Sturm and Legendre symbols for W4."""

from collections import Counter
from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import gcd, lcm, prod, isqrt
import json
from flint import (
    fmpq as Q,
    fmpz as Z,
    fmpz_poly as Poly,
    fmpq_poly as Rat,
    nmod_poly as Mod,
    fmpz_mat as Matrix,
)

w = import_module("2026-12-13-w4-support")
X = Poly([0, 1])


def connected(edges, t):
    links = [set() for j in range(12)]
    for j, (a, b) in enumerate(edges):
        if j not in t:
            links[a].add(b)
            links[b].add(a)
    reached = {0}
    queue = [0]
    for a in queue:
        for b in links[a] - reached:
            reached.add(b)
            queue.append(b)
    return len(reached) == 12


def det(A):
    n = len(A)
    return sum(
        (-1) ** sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        * prod(a[p[i]] for i, a in enumerate(A))
        for p in permutations(range(n))
    )


def resultant(T, S):
    # S annihilates a channel direction (x,y,1) at a nonzero prepared
    # charge iff the following four cubics vanish simultaneously.
    A = []
    for i in S:
        U = [[Q(v) for v in row[:3]] for row in T["all_currents"][i]]
        scale = lcm(*(int(c.q) for row in U for c in row))
        A.append([list(map(int, [v * scale for v in row])) for row in U])
    H = []
    for b in combinations(A, 3):
        P = [Poly([]) for j in range(4)]
        for choices in product(range(3), repeat=3):
            P[choices.count(1)] += Matrix(
                [[u[h] for u in r] for h, r in zip(choices, b)]
            ).det() * X ** choices.count(0)
        g = gcd(*(int(c) for f in P for c in f))
        assert g > 0
        H.append([f // g for f in P])
    f = det(H)
    assert f.degree() == 6
    f //= f.content()
    assert f.discriminant()
    # First column of adj(H), checked in the quotient at all six roots.
    a, b, c, d = [
        (-1) ** j * det([r[:j] + r[j + 1 :] for r in H[1:]]) for j in range(4)
    ]
    assert not Rat(a).gcd(Rat(f)).degree()
    assert not (Rat(a * c - b * b) % Rat(f)) and not (Rat(a * d - b * c) % Rat(f))
    return f


def sturm(f):
    seq = [Rat(f), Rat(f.derivative())]
    while seq[-1].degree():
        seq.append(-(seq[-2] % seq[-1]))

    def variations(z):
        signs = [
            z ** t.degree() * (1 if t.leading_coefficient() > 0 else -1) for t in seq
        ]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return variations(-1) - variations(1)


def primes(start, stop):
    for p in range(start, stop):
        if all(p % w for w in range(2, isqrt(p) + 1)):
            yield p


def galois(f):
    test = {}
    for p in primes(3, 2000):
        u = Mod([int(z % p) for z in f], p)
        if u.degree() != 6:
            continue
        deg = tuple(sorted(g.degree() for g, e in u.factor()[1] if e == 1))
        if deg == (6,):
            test.setdefault("six", p)
        if deg == (1, 5):
            test.setdefault("five", p)
        if deg in [(1, 2, 3), (1, 1, 1, 1, 2)]:
            test.setdefault("two", p)
        if len(test) == 3:
            return test
    raise AssertionError()


def split(D):
    pivots = {}
    used = []
    for p in primes(10007, 20000):
        bits = [pow(int(z % p), (p - 1) // 2, p) for z in D]
        if not all(bits):
            continue
        v = sum(int(t == p - 1) << i for i, t in enumerate(bits))
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                used.append(p)
                break
            v ^= pivots[j]
        if len(pivots) == len(D):
            return used
    raise AssertionError()


def check():
    table = w.read(w.FIRST.parent / "kernels.json")
    ids = [
        u["index"]
        for u in table
        if u["core"] == "W4"
        and u["classification"] == "R2"
        and any(map(Q, u["channels"].values()))
    ]
    assert len(ids) == 114
    S = list(combinations(range(16), 4))
    for i in ids:
        S = [t for t in S if connected(table[i]["original_edges"], t)]
    assert len(S) == 18
    T = {v["index"]: v for v in w.read(w.FIRST / "wheels.json") if v["index"] in ids}
    obs = [dict(edges=t, real=sturm(resultant(T[244], t))) for t in S]
    assert Counter(z["real"] for z in obs) == {4: 12, 2: 6}
    T.update({v["index"]: v for v in w.read(w.FIRST / "wheel_r24.json")})
    rec = []
    disc = []
    for i in ids:
        f = resultant(T[i], (0, 1, 3, 4))
        disc.append(f.discriminant())
        rec.append(
            dict(
                index=i,
                real=sturm(f),
                factors=galois(f),
                hash=sha256(str(f).encode()).hexdigest(),
            )
        )
    return dict(
        obstructions=obs,
        records=rec,
        counts=dict(sorted(Counter(z["real"] for z in rec).items())),
        legendre=split(disc),
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
