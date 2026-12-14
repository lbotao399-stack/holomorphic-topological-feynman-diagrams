"""Recover the fixed elliptic shape from grounded network voltages."""

from importlib import import_module
from itertools import product
from math import isqrt
import json
from flint import fmpq as Q, fmpq_mat as Matrix

prior = import_module("2026-12-13-cartan-fiber")
base = prior.here


def root(x):
    assert x > 0
    v = Q(isqrt(int(x.p)), isqrt(int(x.q)))
    assert v * v == x
    return v


def probe(E, record, entry, trial):
    s, m, _ = record["chosen"]
    remain = [e for e in E if not set(e) & set(record["triangle"])]
    T = record["terminals"]
    U = record["neighbours"]
    R = [e for e in remain if s not in e]
    star = [tuple(sorted([s, n])) for n in U]
    ground = prior.network(R, T, U)
    full = prior.network(R + star, T)
    if trial:
        values = {
            e: Q((E.index(e) ** 2 + 11 * trial + 3 * E.index(e)) % 31 + 1, trial + 2)
            for e in remain
        }
    else:
        values = {e: Q(E.index(e) + 1) for e in remain}
    H, det, _ = full([values[e] for e in R + star])
    y, z = record["lengths"]
    r, t, a, b = entry["lengths"]
    assert set(R) == {E[i] for i in [r, t, a, b, y, z]}
    calls = 0

    def point(i, j, k, l):
        nonlocal calls
        pts = values.copy()
        for ix, p in zip([y, z, r, t], [i, j, k, l]):
            pts[E[ix]] = p
        G, d, _ = ground([pts[e] for e in R])
        calls += 1

        def block(i, j):
            return Matrix([[G[a + i, b + j] for b in range(2)] for a in range(2)])

        D = block(0, 0) - H
        W = block(0, 2)
        N = block(2, 2)
        A = d * D.det()
        adj = Matrix([[D[1, 1], -D[0, 1]], [-D[1, 0], D[0, 0]]])
        deltas = prior.triple(W.transpose() * adj * W * d - A * N)
        return A, d * W.det(), deltas

    y0, z0, r0, t0 = [values[E[i]] for i in (y, z, r, t)]
    A, B, deltas = point(y0, z0, r0, t0)
    assert B * B == A * det and A > 0 and B and deltas == [A * values[e] for e in star]

    def pair(k, l):
        def take(i, j):
            A, B, M = point(Q(i), Q(j), k, l)
            return Matrix([[A, M[U.index(m)]]])

        W = Matrix([[1, i, j, i * j] for i, j in product([1, 2], repeat=2)])
        Z = Matrix([take(i, j).tolist()[0] for i, j in product([1, 2], repeat=2)])
        coeff = W.solve(Z)
        assert Matrix([[1, 5, 3, 15]]) * coeff == take(5, 3)
        (a, b), (g, d), (f, e), (o, h) = coeff.tolist()
        assert g == f == -h and not o
        c = a + d + e
        return [c, c * c - 4 * (d * e + g * b)]

    grid = list(product([0, 1, 2], repeat=2))
    V = Matrix([[i**a * j**b for a, b in grid] for i, j in grid])
    coeff = V.solve(Matrix([pair(r0 + i, t0 + j) for i, j in grid]))
    c0, c2 = coeff[0, 0], coeff[0, 1]
    h = root(c2)
    hr, ht = coeff[3, 1] / (2 * h), coeff[1, 1] / (2 * h)
    hrt = (coeff[4, 1] - 2 * hr * ht) / (2 * h)
    keys = [0, 1, 3, 4]
    assert all(not coeff[j, 0] for j in range(9) if j not in keys)
    C = [coeff[j, 0] for j in keys]
    Hq = [h, ht, hr, hrt]

    def val(K, u, v):
        return K[0] + K[1] * v + K[2] * u + K[3] * u * v

    for i, j in grid + [(7, 11)]:
        h2 = sum(coeff[k, 1] * i**a * j**b for k, (a, b) in enumerate(grid))
        assert val(Hq, i, j) ** 2 == h2
        if i == 7:
            assert pair(r0 + i, t0 + j) == [val(C, i, j), h2]
    k = c0 / h
    kp = (C[1] - k * ht) / h
    if "shape" in entry:
        assert kp and k * k != 1
        if not trial:
            assert Q(entry["shape"]) == k and Q(entry["derivative"]) == kp
        for step in [Q(1, 101), Q(-1, 127)]:
            delta = (
                -(C[2] - k * hr) * step / ((C[1] - k * ht) + (C[3] - k * hrt) * step)
            )
            c, H2 = pair(r0 + step, t0 + delta)
            assert r0 + step > 0 and t0 + delta > 0 and c == k * root(H2)
    else:
        assert k * k == 1 and not kp
    return dict(
        trial=trial,
        ratio=str(k),
        derivative=str(kp),
        square=list(map(str, Hq)),
        calls=calls,
    )


def transport():
    # After clearing denominators the residual has degrees at most (4,4,1).
    count = 0
    for k, p, v in product([Q(-5), Q(3)], range(-2, 3), range(3, 8)):
        P = lambda u: u**4 - 2 * k * u * u + 1
        D = lambda u: 4 * u**3 - 4 * k * u
        numerator = (D(p) + D(v)) * (v - p) + 2 * (P(p) - P(v))
        assert numerator == 2 * (v - p) ** 2 * (v * v - p * p)
        count += 1
    return count


def control(entry):
    e = Q(1, 100)
    # Lengths x_9 and x_11 held at 10 and 12. The response and positive
    # domain are the ones in the production scalar control.
    a = Q(5)
    b = a + e
    prefactor = (2 * e) * (1 - 1 / (1 + e)) / 148
    J = Q(1369 * 5469, 81200 * 22 * 20)
    integral = prefactor * J / 2455
    argument = a * (1573 * b - 2455) / (b * (1573 * a - 2455))
    assert integral == Q(entry["coefficient"]) and argument == Q(entry["log_argument"])
    return dict(coefficient=str(integral), log_argument=str(argument))


def main():
    rows = json.loads((base / "cartan/fiber.json").read_bytes())["cores"]
    entries = json.loads((base / "cartan/ninth.json").read_bytes())["cores"]
    graphs = json.loads((base / "census/receipt_10.json").read_bytes())["census"][
        "core_rows"
    ]
    data = {
        j: [
            probe([tuple(e) for e in graphs[int(j)]["edges"]], row, entries[j], trial)
            for trial in range(3)
        ]
        for j, row in rows.items()
    }
    return dict(
        cores=data,
        solves=sum(a["calls"] for v in data.values() for a in v),
        transport=transport(),
        control=control(entries["50"]["control"]),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, sort_keys=True))
