"""Reverse-basis local tests and exact derivative signs on three edge pencils."""

from importlib import import_module
from flint import fmpq as Q, fmpz_mat as Z, fmpq_mat as M, fmpq_poly as P
from math import prod
import json

u = import_module("2026-12-13-z5-extra")
g = u.geom


def test(d):
    i = d["index"]
    data = json.loads((u.m.base.BULK / f"current_{i}.json").read_bytes())
    K = u.vector(data["bare"])
    rows = []
    for v in reversed(data["currents"]):
        r = g.primitive(
            [K[0] * w[j] - K[j] * w[0] for w in map(u.vector, v) for j in range(1, 5)]
        )
        if Z(rows + [r]).rank() > len(rows):
            rows.append(r)
    A = g.minors(rows, 4, 4)
    coeff = d["rational"]["quartic"]
    assert len(A) == 5 and Z(A).rank() == Z(A + [coeff]).rank() == 5
    p = d["rational"]["prime"]
    q = p * p
    powers = g.terms(4)
    t = [x % q for x in coeff]
    count = 0
    for h in range(3):
        for a in range(p if h > 0 else q):
            for b in range(p if h > 1 else q):
                T = [[1, a, b], [p * a, 1, b], [p * a, p * b, 1]][h]
                m = [T[j] ** k for j in range(3) for k in range(5)]
                assert (
                    sum(
                        c * m[e] * m[5 + f] * m[10 + j]
                        for c, (e, f, j) in zip(t, powers)
                    )
                    % q
                )
                count += 1
    assert count == q * (q + p + 1)
    R = g.algebra(A, 4)
    h = P([Q(z) for z in R["c_of_b"]])
    f = P(R["polynomial"])
    X = P([0, 1])
    basis = [(X**j * h**k) % f for i0, j, k in g.terms(3)]
    grad = []
    for w in (1, 2):
        grad.append(
            [
                sum(
                    (
                        Q(c)
                        * e[w]
                        * basis[
                            g.terms(3).index(
                                tuple(a - int(k == w) for k, a in enumerate(e))
                            )
                        ]
                        for e, c in zip(powers, v)
                        if e[w]
                    ),
                    P([]),
                )
                for v in A
            ]
        )
    middle = []
    error = []
    for lo, hi in d["real"]["roots"]:
        L, U = 1 / Q(hi), 1 / Q(lo)
        assert L < U and f(L) * f(U) < 0
        B = (L + U) / 2
        E = (U - L) / 2
        for v in grad:
            middle.append([z(B) for z in v])
            error.append(
                [sum(abs(a) * E**j for j, a in enumerate(z(X + B)) if j) for z in v]
            )
    signs = []
    for T in d["real"]["directions"]:
        z = M(
            middle
            + [
                [
                    sum(
                        c * prod(v**a for v, a in zip(T, e))
                        for c, e in zip(row, powers)
                    )
                    for row in A
                ]
            ]
        )
        b = M([list(map(abs, v)) for v in z.inv().tolist()])
        err = max(sum(r) for r in (M(error) * b).tolist())
        assert err < 1
        signs.append(1 if z.det() > 0 else -1)
    assert prod(signs) == -1
    return dict(index=i, modulus=q, points=count, signs=signs)


if __name__ == "__main__":
    print(
        json.dumps(
            [
                test(v)
                for v in json.loads((u.m.base.BULK / "four_readings.json").read_bytes())
            ],
            indent=1,
        )
    )
