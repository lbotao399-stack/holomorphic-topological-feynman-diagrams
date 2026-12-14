"""Exact directional certificates for the two asymmetric Z5 reductions."""

from itertools import combinations, product
from math import gcd, lcm, prod
from pathlib import Path
import json

from flint import fmpq, fmpq_mat as M, fmpz_mat as Z, nmod_poly
import numpy as np

CHANNELS = ["1", "z3", "z5", "z7", "z3*z3"]


def primitive(row):
    row = list(map(fmpq, row))
    den = lcm(*(int(x.q) for x in row))
    values = [int(den * x) for x in row]
    g = gcd(*values)
    return [v // g for v in values] if g else values


def load(index):
    data = json.loads(Path(f"current_{index}.json").read_text())
    k = 3 if index == 117 else 4

    def vector(v):
        assert set(v) <= set(CHANNELS[: k + 1])
        return [fmpq(v.get(key, "0")) for key in CHANNELS[: k + 1]]

    K = vector(data["bare"])
    assert K[0]
    rows = []
    for edge in data["currents"]:
        rows.append(
            primitive(
                [
                    K[0] * v[j] - v[0] * K[j]
                    for v in map(vector, edge)
                    for j in range(1, k + 1)
                ]
            )
        )
    I = []
    for i in range(16):
        if Z([rows[j] for j in I + [i]]).rank() > len(I):
            I.append(i)
    assert I == [0, 1, 3, 7, 10]
    return rows, I


def terms(d):
    return [(d - t, t - j, j) for t in range(d + 1) for j in range(t + 1)]


def minors(rows, d, k):
    # All order-d minors in the monomial basis terms(d).
    T = terms(d)
    summands = [
        (a, T.index(tuple(a.count(j) for j in range(3))))
        for a in product(range(3), repeat=d)
    ]
    out = []
    for block in combinations(rows, d):
        for cols in combinations(range(k), d):
            w = [0] * len(T)
            for a, t in summands:
                w[t] += int(
                    Z([[u[k * x + j] for j in cols] for u, x in zip(block, a)]).det()
                )
            out.append(w)
    return out


def algebra(forms, d):
    # Solve top degree after setting a=1. Matrix rows represent images.
    T = terms(d)
    L = len(T) - d - 1
    lead = M([w[L:] for w in forms])
    assert lead.det()
    top = (lead.inv() * M([[-v for v in w[:L]] for w in forms])).tolist()
    basis = [[int(r == s) for s in range(L)] for r in range(L)]

    def op(j):
        return M(
            [(basis + top)[T.index((a - 1, b + 1 - j, c + j))] for a, b, c in T[:L]]
        )

    U, V = op(0), op(1)
    assert U * V == V * U
    powers = [M(basis)]
    for _ in range(2 * L - 2):
        powers.append(powers[-1] * U)
    K = M([p.tolist()[0] for p in powers[:L]])
    assert K.det()
    g = M([V.tolist()[0]]) * K.inv()
    assert V == sum((g[0, j] * p for j, p in enumerate(powers[:L])), M(L, L))
    # Exact real count by the trace quadratic form in powers of b.
    trace = [sum(p[i, i] for i in range(L)) for p in powers]
    signs = [1]
    for i in range(1, L + 1):
        det = M([[trace[u + v] for u in range(i)] for v in range(i)]).det()
        assert det
        signs.append(1 if det > 0 else -1)
    real = sum(i * j for i, j in zip(signs, signs[1:]))
    p = primitive(U.charpoly())
    derivatives = []
    for var in (1, 2):
        derivatives.extend(
            M(
                [
                    [
                        w[T.index(tuple(x + int(j == var) for j, x in enumerate(t)))]
                        * (t[var] + 1)
                        for t in terms(d - 1)
                    ]
                    for w in forms
                ]
            )
            .transpose()
            .tolist()
        )
    rank = M(derivatives).rank()
    assert rank == d + 1
    return dict(
        polynomial=p,
        real=real,
        trace_signs=signs,
        derivative_rank=rank,
        c_of_b=[str(z) for z in g.entries()],
    )


def projective(p):
    for i in range(3):
        for r in product(range(p), repeat=2 - i):
            yield (0,) * i + (1,) + r


def saturation(b):
    h = Z(b.transpose().hnf().tolist()[: b.nrows()]).transpose()
    a = h.inv() * b
    assert all(x.q == 1 for x in a.entries())
    return h.inv(), np.array([int(x) for x in a.entries()], dtype=object).reshape(
        b.nrows(), b.ncols()
    )


def three(rows):
    # Saturate each flattening by a constant rational basis change.
    A = np.array(rows, dtype=object).reshape(5, 3, 3)
    R = M([[int(i == j) for j in range(5)] for i in range(5)])
    for axis in range(3):
        B = A.swapaxes(0, axis)
        h, w = saturation(Z(B.reshape(len(B), -1).tolist()))
        B[:] = w.reshape(B.shape)
        if axis == 0:
            R = h
        if axis == 1:
            direction = h
        if axis == 2:
            period = h
    T = M([[0, -3, 1, 0, 0], [0, -5, 0, 1, 0], [0, 0, 0, 0, 1]])
    L = [primitive(w) for w in (T * R).tolist()]
    W = (T * M(A.reshape(5, -1).tolist())).tolist()
    vals = [
        int(
            Z(
                [
                    [int(sum(d[i] * v[3 * i + j] for i in range(3))) for j in range(3)]
                    for v in W
                ]
            ).det()
        )
        % 17
        for d in projective(17)
    ]
    assert all(vals)
    raw = (Z(L) * Z(rows)).tolist()
    # Reproduce the test cubic directly from the reported linear forms.
    result = []
    for row in raw:
        result.append(
            primitive(
                (
                    direction
                    * M([row[3 * j : 3 * j + 3] for j in range(3)])
                    * period.transpose()
                ).entries()
            )
        )
    assert [primitive(r) for r in W] == result
    (F,) = minors(result, 3, 3)
    assert primitive(minors(raw, 3, 3)[0]) == F
    assert all(
        sum(v * prod(x**s for x, s in zip(a, t)) for v, t in zip(F, terms(3))) % 17
        for a in projective(17)
    )
    return dict(
        weights=L,
        modulus=17,
        tested=len(vals),
        direction=[[str(v) for v in r] for r in direction.tolist()],
        cubic=F,
    )


def four(rows, forms):
    # A primitive combination of the five quartics. Every such combination
    # is a determinant of four row combinations, up to a common scalar.
    h, B = saturation(Z([primitive(w) for w in forms]))
    p = 19
    y = [1, 40, 233, 85, 346]
    F = (np.array(y, dtype=object) @ B).tolist()
    singular = []
    for a in projective(p):
        v = sum(w * prod(x**u for x, u in zip(a, t)) for w, t in zip(F, terms(4)))
        if v % p:
            continue
        for j in range(3):
            grad = sum(
                w
                * t[j]
                * prod(x ** (u - int(j == l)) for l, (x, u) in enumerate(zip(a, t)))
                for w, t in zip(F, terms(4))
                if t[j]
            )
            assert grad % p == 0
        assert v % (p * p)
        singular.append([a, v // p % p])
    den = [gcd(*w) for w in forms]
    z = (M([y]) * h).entries()[::-1]
    kernel = primitive([(-1) ** j * w / den[4 - j] for j, w in enumerate(z)])
    i = next(j for j, v in enumerate(kernel) if v)
    L = [
        [kernel[i] * int(j == k) - kernel[k] * int(j == i) for j in range(5)]
        for k in range(5)
        if k != i
    ]
    W = (Z(L) * Z(rows)).tolist()
    (G,) = minors(W, 4, 4)
    assert Z([F, G]).rank() == 1 and any(G)
    assert primitive(G) == F
    return dict(weights=L, modulus=p * p, singular=singular, quartic=F)


def supports(index, E):
    graph = json.loads(Path("../fiveloop/enum_d3.json").read_text())["bulk3"][index]
    assert graph["index"] == index and graph["S0"] == [8, 9, 10, 11]
    # Complement is a forest with exactly one source per component.
    sets = []
    for I in combinations(range(16), 8):
        C = list(range(8)) + [8] * 4
        for t, (u, v) in enumerate(graph["edges"]):
            if t in I:
                continue
            if C[u] == C[v]:
                break
            C = [C[u] if w == C[v] else w for w in C]
        else:
            assert Z([E[j] for j in I]).rank() == 5
            sets.append(I)
    return sets


def proof(index):
    E, I = load(index)
    S = [E[j] for j in I]
    assert Z(minors(S, 3, len(S[0]) // 3)).rank() == 10
    eight = supports(index, E)
    record = dict(
        index=index, basis=I, cubic_rank=10, eight_sets=len(eight), example=eight[0]
    )
    if index == 117:
        record["rational"] = three(S)
        record["real_edges"] = [0, 1, 3, 13]
        record["real"] = algebra(minors([E[j] for j in record["real_edges"]], 3, 3), 3)
        assert record["real"]["real"] == 0
    else:
        forms = minors(S, 4, 4)
        q = algebra(forms, 4)
        assert q["real"] == 6
        for p, expected in [(17, [1, 9]), (19, [10]), (43, [1, 2, 7])]:
            f = nmod_poly([v % p for v in q["polynomial"]], p)
            assert sorted(g.degree() for g, m in f.factor()[1] if m == 1) == expected
        record["exceptional"] = q
        record["rational"] = four(S, forms)
    return record


if __name__ == "__main__":
    print(json.dumps([proof(i) for i in (117, 127)], indent=1))
