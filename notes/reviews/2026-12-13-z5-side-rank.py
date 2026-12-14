"""Evaluate ternary quintics and the dual cubics by finite differences."""

from itertools import combinations
from fractions import Fraction
from math import prod, comb
from pathlib import Path
import json
from flint import nmod_mat, fmpq_mat, fmpq

root = Path(__file__).resolve().parents[2] / "explore/circuit-general"
p = 1000000007
columns = ("1", "z3", "z5", "z3*z3", "z7")
seven = (82, 83, 94, 95, 96, 144, 185)
five = (82, 95, 96, 144, 83)
labels = (8, 9, 10)


def field(q):
    v = Fraction(q)
    return v.numerator * pow(v.denominator, -1, p) % p


def tensor(i, scalar=field):
    if i in (83, 94):
        d = json.loads((root / f"bulk3-star/graph_{i:03d}.json").read_bytes())[
            "first_current_coefficients"
        ]
    else:
        d = json.loads((root / f"bulk3-angular/current_{i}.json").read_bytes())[
            "currents"
        ]
    assert len(d) == 16 and all(
        len(Y) == 3 and all(set(c) <= set(columns) for c in Y) for Y in d
    )
    return [[[scalar(v.get(k, 0)) for k in columns] for v in e] for e in d]


def points(n, s):
    if n == 1:
        yield (s,)
        return
    for a in range(s + 1):
        for b in points(n - 1, s - a):
            yield (a,) + b


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % p


def primal(T, label, choices=seven):
    tests = []
    for v in points(3, 5):
        M = [[dot(v, c) for c in zip(*T[i][label])] for i in choices]
        tests.append([int(nmod_mat(list(t), p).det()) for t in combinations(M, 5)])
    assert len(tests) == len(tests[0]) == 21
    d = int(nmod_mat(tests, p).det())
    assert d
    return d


nine = (82, 83, 84, 94, 95, 96, 144, 170, 185)
prefix = (0, 1, 3, 7, 11, 5)


def dual(T, profile):
    cubics = [
        (i, indices) for i, slots in profile for indices in combinations(slots, 3)
    ]
    d = 2 * len(profile) + 1
    idx = {e: j for j, e in enumerate(points(5, d - 3))}
    N = len(idx)
    M = nmod_mat(comb(d + 4, 4), len(cubics) * N, p)
    for r, v in enumerate(points(5, d)):
        weights = []
        for delta in points(5, 3):
            e = tuple(h - l for h, l in zip(v, delta))
            if e in idx:
                weights.append((idx[e], prod(comb(h, l) for h, l in zip(v, e))))
        for s, (i, slot) in enumerate(cubics):
            D = int(nmod_mat([[dot(v, t) for t in T[i][j]] for j in slot], p).det())
            for c, w in weights:
                M[r, s * N + c] = D * w % p
    rank = M.rank()
    assert rank == M.nrows(), (profile, M.nrows(), rank)
    return dict(profile=profile, degree=d, size=[M.nrows(), M.ncols()], rank=rank)


profiles = [
    [(82, 6), (94, 3)],
    [(83, 5), (82, 4)],
    [(94, 5), (82, 3), (83, 3)],
    [(94, 4), (83, 4), (82, 3)],
    [(94, 4), (83, 3), (82, 3), (95, 3)],
    [(83, 3), (94, 3), (82, 3), (95, 3), (96, 3)],
]


def caps(i):
    Z = tensor(i, fmpq)
    return [fmpq_mat([sum(row, []) for row in Z]).rank(), fmpq_mat(sum(Z, [])).rank()]


def run(ids=nine):
    T = {i: tensor(i) for i in ids}
    results = [dual(T, [(i, prefix[:n]) for i, n in profile]) for profile in profiles]
    return dict(
        prime=p,
        exact={i: caps(i) for i in ids},
        common=[
            (g, [primal(T, j, g) for j in range(16)]) for g in combinations(ids, 7)
        ],
        independent=dual(T, [(i, labels) for i in five]),
        profiles=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
