"""Independent direct Lie differentiation and polarized sewing at rank four."""

import json
import subprocess
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import lcm
from pathlib import Path
from random import Random
from subprocess import check_output

import flint

src = Path(__file__).resolve().parents[1]
data = json.loads((src / "ninth.json").read_text())
coefficients = list(map(F, data["coefficients"]))
basis = data["basis"]
rng = Random(295)


def add(*items):
    return tuple(map(sum, zip(*items)))


def mul(k, v):
    return tuple(k * x for x in v)


def dot(p, u):
    return sum(a * b for a, b in zip(p, u))


@lru_cache(maxsize=16384)
def det(*rows):
    return int(flint.fmpz_mat(rows).det())


def d4(P, I):
    return det(*(P[i] for i in I))


def actual_B(requests, terms):
    denominator = lcm(*(v.denominator for v in terms if v))
    inp = [sum(bool(t) for t in terms)]
    for row, v in zip(basis, terms):
        if not v:
            continue
        inp += [int(v * denominator)]
        for b in row:
            inp.extend(i for i in range(9) if (b >> i) & 1)
    inp += [len(requests)]
    for p in requests:
        inp.extend(v for t in p for v in t)
    result = check_output([exe], input=" ".join(map(str, inp)).encode()).split()
    assert len(result) == len(requests)
    return {k: F(int(v), denominator) for k, v in zip(requests, result)}


@lru_cache(maxsize=16384)
def JK(p):
    if len(p) == 5:
        return det(*p[1:]) ** 2
    assert len(p) == 7
    # choose unordered pair of 4-subsets with unique common vertex
    rows = list(combinations(range(7), 4))
    products = 0
    for i, I in enumerate(rows):
        d = d4(p, I)
        if d:
            products += d**2 * sum(
                d4(p, J) ** 2 for J in rows[:i] if len(set(I) & set(J)) == 1
            )
    return F(products, 10)


def sew(P, U, l, m, B=None):
    # 1,2,3,4 external vectors on the left, exchange if the potential is differentiated on the right.
    # U indexed by 0..4. Enumerate exactly one orientation when l=m (half bracket).
    total = F(0)
    for n in [l] if l == m else [l, m]:
        for r in (2, 4):
            for I in combinations(range(5), r):
                T = tuple(i for i in range(5) if i not in I)
                sign = (-1) ** sum(j > k for j in I for k in T)
                v = tuple(U[j] for j in I)
                for Fset in combinations(range(5, len(P)), n - r - 1):
                    first = tuple(P[j] for j in I + Fset)
                    k = add(*first)
                    if r == 4:
                        z = sign * det(*v) * dot(k, U[T[0]])
                    else:
                        current = add(mul(dot(k, v[1]), v[0]), mul(-dot(k, v[0]), v[1]))
                        z = sign * det(current, *(U[j] for j in T))
                    if not z:
                        continue
                    L = tuple(sorted(first + (mul(-1, k),)))
                    R = tuple(
                        sorted(
                            (k,)
                            + tuple(P[j] for j in range(len(P)) if j not in I + Fset)
                        )
                    )
                    a = 1
                    for p in sorted((L, R), key=len):
                        if not a:
                            break
                        a *= JK(p) if len(p) < 9 else B[p]
                    total += a * z
    return total


def d_op(P, U):
    # exact vector and form Lie derivatives on external waves
    z = {}
    for i, j in combinations(range(len(P)), 2):
        if i >= 5:
            break
        left = tuple(U[h] for h in range(5) if h not in (i, j))
        if j < 5:
            fused = add(mul(dot(P[j], U[i]), U[j]), mul(-dot(P[i], U[j]), U[i]))
            value = (-1) ** (i + j) * det(fused, *left)
        else:
            value = (-1) ** (i + 1) * dot(P[j], U[i]) * det(*left)
        merged = tuple(
            sorted(
                (add(P[i], P[j]),)
                + tuple(P[h] for h in range(len(P)) if h not in (i, j))
            )
        )
        z[merged] = z.get(merged, 0) + value
    return z


def transverse(p):
    v = tuple(rng.randint(-2, 2) for _ in p)
    a = next(i for i, t in enumerate(p) if t)
    return tuple(v[i] * p[a] - int(i == a) * dot(p, v) for i in range(4))


def profile(n):
    while True:
        p = [tuple(rng.randint(-2, 2) for j in range(4)) for i in range(n - 1)]
        p.append(mul(-1, add(*p)))
        if all(any(t) for t in p):
            return p


def calibration():
    for _ in range(3):
        p = profile(8)
        u = [transverse(q) for q in p[:5]]
        z = d_op(p, u)
        k = sum(a * JK(q) for q, a in z.items())
        j = sew(p, u, 5, 5)
        assert k + j == 0
        print("QK, JJ/2", k, j)
    p = profile(10)
    inputs = []
    for i in range(18):
        rng.shuffle(p)
        u = [transverse(q) for q in p[:5]]
        inputs.append((d_op(p, u), sew(p, u, 5, 7)))
    requests = sorted({q for z, b in inputs for q in z})
    B = [actual_B(requests, [int(i == j) for j in range(10)]) for i in range(10)]
    rows = [
        [sum(a * b[q] for q, a in z.items()) for b in B] + [right]
        for z, right in inputs
    ]
    m = flint.fmpq_mat([[str(v) for v in row] for row in rows])
    r, rank = m.rref()
    print("Q B = JK, rank", rank, "coefficients", [str(r[i, 10]) for i in range(rank)])
    assert rank == 10
    assert all(r[i, j] == int(i == j) for i in range(10) for j in range(10))
    assert all(str(r[i, 10]) == str(v) for i, v in enumerate(coefficients))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "exact"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-ftrapv",
                "-O3",
                Path(__file__).with_name("exact.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        calibration()
        for s in (src / "seven_plane.log").read_text().splitlines():
            rec = json.loads(s)
            p = [tuple(z[:4]) for z, u in rec["waves"]]
            u = [tuple(u[:4]) for z, u in rec["waves"][:5]]
            assert not any(add(*p))
            assert all(not dot(a, b) for a, b in zip(p, u))
            requests = set()
            for ix in combinations(range(12), 4):
                if d4(p, ix):
                    k = add(*(p[i] for i in ix))
                    requests.add(
                        tuple(sorted([k] + [q for i, q in enumerate(p) if i not in ix]))
                    )
            B = actual_B(sorted(requests), coefficients)
            jb = sew(p, u, 5, 9, B)
            kk = sew(p, u, 7, 7)
            print(rec["seed"], len(requests), jb, kk, kk - jb, flush=True)
            assert kk == F(rec["half"]) and jb != kk
