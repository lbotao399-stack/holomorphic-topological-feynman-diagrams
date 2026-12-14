"""Simultaneous directional certificates on all 27 rational nine-label candidates."""

from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
import argparse, json
import numpy as np
from flint import fmpz_mat
from sympy import primerange

here = Path(__file__).resolve().parent
K = json.loads(
    (
        here.parents[1] / "explore/circuit-general/twistor-completion/kernels.json"
    ).read_bytes()
)
cuts = json.loads((here / "2026-12-13-twistor-uniform.json").read_bytes())
E = cuts["all_nine"]["survivors"]
closed = cuts["closed_nine"]["survivors"]
assert len(E) == 27 and all(v in E for v in closed)


@cache
def projective(d, p):
    points = []
    for k in range(d):
        for a in product(range(p), repeat=d - 1 - k):
            points.append((0,) * k + (1,) + a)
    Z = np.array(points, dtype=np.int64)
    return np.array(
        [
            Z[:, a] * Z[:, b] * Z[:, c] % p
            for a, b, c in combinations_with_replacement(range(d), 3)
        ]
    )


def test(rec):
    i = rec["index"]
    d = int(K[i]["classification"][1])
    B = list(map(Fraction, rec["bare"]))
    assert not any(B[d + 1 :])
    pivot = next(k for k, c in enumerate(B) if c)
    refs = [j for j in range(d + 1) if j != pivot]
    rows = []
    for row in rec["all_currents"]:
        vectors = []
        for cell in row:
            Y = list(map(Fraction, cell))
            assert not any(Y[d + 1 :])
            vectors.append([B[pivot] * Y[j] - B[j] * Y[pivot] for j in refs])
        D = lcm(*(u.denominator for v in vectors for u in v))
        rows.append([[int(x * D) for x in v] for v in vectors])
    mono = list(combinations_with_replacement(range(d), 3))
    slots = [
        (a, b, c, mono.index(tuple(sorted((a, b, c)))))
        for a, b, c in product(range(d), repeat=3)
    ]

    @cache
    def cubic(triple):
        p, q, r = (rows[x] for x in triple)
        terms = [0] * len(mono)
        for a, b, c, j in slots:
            terms[j] += (
                p[0][a] * (q[1][b] * r[2][c] - q[2][c] * r[1][b])
                + p[1][b] * (q[2][c] * r[0][a] - q[0][a] * r[2][c])
                + p[2][c] * (q[0][a] * r[1][b] - q[1][b] * r[0][a])
            )
        g = gcd(*terms) or 1
        return [t // g for t in terms]

    def witness(cut):
        basis = []
        for tri in combinations(cut, 3):
            v = cubic(tri)
            if any(v) and fmpz_mat([*basis, v]).rank() > len(basis):
                basis.append(v)
                if len(basis) == len(mono):
                    return 1
        assert cut not in closed, (i, cut, len(basis))
        for p in primerange(11, 181):
            coeff = np.array([[x % p for x in v] for v in basis], dtype=np.int64)
            if ((coeff @ projective(d, p)) % p).any(axis=0).all():
                return int(p)
        raise ArithmeticError((i, cut, len(basis)))

    proof = [witness(cut) for cut in E]
    return dict(
        index=i,
        rank=d,
        currents_sha256=sha256(json.dumps(rec["all_currents"]).encode()).hexdigest(),
        tests=proof,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("archives", nargs="+", type=Path)
    p.add_argument("--indices", nargs="+", type=int)
    args = p.parse_args()
    cases = {}
    for folder in args.archives:
        if folder.is_file():
            rows = json.loads(folder.read_bytes())
        else:
            rows = [
                json.loads(f.read_bytes())
                for kind in ("*/channels.json", "*/wheel.json")
                for f in folder.glob(kind)
            ]
        for row in rows:
            assert row["index"] not in cases
            cases[row["index"]] = row
    for i in sorted(args.indices or cases):
        print(json.dumps(test(cases[i])), flush=True)


if __name__ == "__main__":
    main()
