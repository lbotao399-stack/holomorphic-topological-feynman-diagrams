"""A simple-pole test for the integrated sixth-power density on core 64."""

from hashlib import sha256
from itertools import product
from math import comb, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess, sys
from flint import nmod_mat, nmod_poly
from poles import P, GRID, evaluator, field, helper, read, setup, reduced_moments
from tripod import odd


def samples(A0, B, C, V):
    for y in range(1, 15):
        A = A0 + y
        D = ((B + C) * A + B * C) % P
        u2 = (D + A + B) % P
        a, b, c = (
            (A * D * pow(u2, -1, P)) % P,
            (B * D * pow(u2, -1, P)) % P,
            (C + A * B * pow(u2, -1, P)) % P,
        )
        for k in GRID:
            T = list(range(1, 16))
            T[:3] = [x + 1 for x in k]
            T[11] = y
            T[14] = D
            f, g, h = [z + w for z, w in zip(T, (a, b, c))]
            U = V * u2 * (f * g + g * h + h * f) % P
            assert U
            yield T, U


def engine(path, data):
    groups, cores = read(path)
    active = [row for row in groups[64] if any(row[3][2])]
    assert len(active) == 1 and active[0][0] == 2135
    for d in (0, 1):
        active[0][3][d] = [0] * 36
    (item,) = setup(cores[64]["edges"], 64, active)
    inputs = [
        " ".join(map(str, helper["nodes"] + helper["weights"])),
        item,
        str(len(data)),
    ]
    inputs += [" ".join(map(str, x)) for x, U in data]
    with TemporaryDirectory() as temp:
        exe = evaluator(Path(temp))
        raw = subprocess.check_output([exe], input=("\n".join(inputs) + "\n").encode())
    c, j, *row = map(int, raw.split())
    assert (c, j) == (64, 2135) and len(row) == 6 * len(data)
    assert all(z == 0 for i, z in enumerate(row) if i % 6 != 2)
    return sha256(raw).hexdigest(), [U**7 * z % P for (_, U), z in zip(data, row[2::6])]


def coefficients(vals, A0):
    # The three incident variables use a lower-set Vandermonde.
    M = nmod_mat(
        [[prod((1 + x) ** e for x, e in zip(k, m)) % P for m in GRID] for k in GRID], P
    )
    n = len(GRID)
    Y = nmod_mat([[vals[n * i + j] for i in range(14)] for j in range(n)], P)
    N = nmod_mat([[pow(A0 + y, r, P) for r in range(12)] for y in range(1, 15)], P)
    X = M.solve(Y)
    B = nmod_mat(N.tolist()[:12], P).solve(nmod_mat(X.transpose().tolist()[:12], P))
    assert N * B == X.transpose()
    return [nmod_poly([int(t) for t in row], P) for row in B.transpose().tolist()]


def beta(k):
    u = 6 - k[1]
    v = 6 - k[2]
    return field(
        4
        * odd(2 * u - 1)
        * odd(2 * v - 1)
        * odd(11 - 2 * u - 2 * v)
        / ((12 - sum(k)) * odd(13))
    )


def expansion(polys, B, C):
    A = nmod_poly([0, 1], P)
    v = B * (1 + C) % P
    H = (1 + B + C) % P
    D = (B + C) * A + B * C
    h = (v + H * A).inverse_series_trunc(12)
    a = (A * D * h).truncate(12)
    b = (B * D * h).truncate(12)
    c = (C + A * B * h).truncate(12)
    d = ((v + H * A) * D.inverse_series_trunc(12)).truncate(12)
    binomial = [1]
    for k in range(1, 12):
        binomial.append(binomial[-1] * (-13 - 2 * k) * H * pow(2 * k * v, -1, P) % P)
    density = 2 * D * nmod_poly(binomial, P)
    basis = {k: (beta(k) * A ** sum(k) * d ** (12 - sum(k))).truncate(12) for k in GRID}
    S = nmod_poly([0], P)
    for f, m in zip(polys, GRID):
        z = nmod_poly([0], P)
        for k in product(*(range(r + 1) for r in m)):
            mult = prod(comb(r, l) for r, l in zip(m, k))
            shifted = prod((-x) ** (r - l) for x, r, l in zip((a, b, c), m, k))
            z += mult * shifted * basis[k]
        S += z.truncate(12) * f
    series = (density * S).truncate(12)
    return [int(series[i]) for i in range(12)]


def cleared(polys, B, C, series):
    # Clear all affine denominators before any Taylor expansion.
    X = nmod_poly([0, 1], P)
    q0 = B * (1 + C) % P
    Q = q0 + (1 + B + C) * X
    D = (B + C) * X + B * C
    N = (X * D, B * D, C * Q + B * X)
    numer = nmod_poly([0], P)
    beta_powers = {k: beta(k) * N[0] ** sum(k) for k in GRID}
    for f, m in zip(polys, GRID):
        z = nmod_poly([0], P)
        for k in product(*(range(r + 1) for r in m)):
            z += (
                prod(comb(r, l) * (-n) ** (r - l) for n, r, l in zip(N, m, k))
                * beta_powers[k]
            )
        numer += 2 * f * Q ** (12 - sum(m)) * z
    assert numer.degree() <= 34
    s = nmod_poly(series, P)
    # Verify a signed square-root identity through all twelve coefficients.
    h = nmod_poly([1], P)
    for _ in range(4):
        h = (
            (h + (Q * pow(q0, -1, P)) * h.inverse_series_trunc(12)) * pow(2, -1, P)
        ).truncate(12)
    assert (s * D**11 * h**15 - numer).truncate(12) == 0
    return [int(numer[i]) for i in range(35)]


def main(path):
    row = json.loads(Path(__file__).with_name("five_lengths.json").read_text())[
        "cores"
    ]["64"]["first"]
    assert row[:8] == [0, 7, 8, 0, 1, 2, 14, 11]
    V, A0, B, C = map(field, row[8:])
    data = list(samples(A0, B, C, V))
    # Check the lower-pole angle coefficient against the earlier moment expansion.
    R = reduced_moments((1, 1, 1))
    assert all(field(R[k][1]) == beta(k) for k in GRID)
    digest, vals = engine(path, data)
    polys = coefficients(vals, A0)
    laurent = expansion(polys, B, C)
    assert laurent[2] and laurent[-1]
    cleared_coefficients = cleared(polys, B, C, laurent)
    return dict(
        graph=2135,
        prime=P,
        settings=len(data),
        digest=digest,
        laurent=laurent,
        cleared=cleared_coefficients,
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))
