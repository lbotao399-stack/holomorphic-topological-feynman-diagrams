"""Rational one-dimensional evaluation of every tripod moment by two substitutions."""

from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import json, runpy
from flint import fmpq as F, fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/five-d-cs-costello/order-six"
frame = runpy.run_path(str(HERE / "2026-12-13-cartan-star.py"))["frame"]
indices = [k for k in product(range(13), repeat=3) if sum(k) < 24]


def delete(E, v):
    omit = [i for i, e in enumerate(E) if v in e]
    slots = [sum(E[i]) - v for i in omit]
    rest = [e for i, e in enumerate(E) if i not in omit]
    T = [i + 1 for i, e in enumerate(E) if i not in omit]
    C, route = frame(rest)
    assert len(C) == 4
    B = fmpz_mat([[i * j for i, j in zip(r, T)] for r in C])
    G = B * fmpz_mat(C).transpose()
    H = fmpq_mat(G).inv()
    V = []
    for i in range(3):
        w = route(slots[(i + 1) % 3], slots[(i + 2) % 3])
        d = fmpq_mat(B) * fmpq_mat([w]).transpose()
        V.append(sum(x * x * t for x, t in zip(w, T)) - (d.transpose() * H * d)[0, 0])
    arms = [sum(V) / 2 - z for z in V]
    assert min(arms) > 0
    return omit, G.det(), arms


def face(A, B, C):
    D = A + B
    E = C / (D + C)

    @cache
    def one(p, n):
        # Return coefficients of sqrt(A*B*E) and atan(sqrt(B*E/A)).
        if p == 0:
            return E**n / (2 * n + 1), F(0)
        if n:
            x, y = one(p - 1, n - 1)
            u, v = one(p, n - 1)
            return (x - A * u) / B, (y - A * v) / B
        if p == 1:
            return F(0), F(1)
        x, y = one(p - 1, 0)
        z = 2 * (p - 1) * A
        return ((A + B * E) ** (1 - p) + (2 * p - 3) * x) / z, (2 * p - 3) * y / z

    @cache
    def lower(p, n, r):
        if r == 0:
            return one(p, n)
        u, v = lower(p, n, r - 1)
        x, y = lower(p, n + 1, r - 1)
        return u - x, v - y

    rows = {}
    for m, n in product(range(13), repeat=2):
        u, v = F(0), F(0)
        for r in range(13 - m):
            h = m + r
            f = (-1) ** r * comb(12 - m, r) * B**h * D ** (n - h) / (2 * h + 1)
            x, y = lower(13 - m, n, 12 + r - n)
            u += f * x
            v += f * y
        rows[m, n] = u, v
    return rows


def moments(a):
    A = [1 / r for r in a]
    table = [face(A[i], A[(i + 1) % 3], A[(i + 2) % 3]) for i in range(3)]
    data = {}
    for k in indices:
        m = [12 - i for i in k]
        out = [F(0)] * 4
        for i in range(3):
            r, q = table[i][m[(i + 1) % 3], m[(i + 2) % 3]]
            h = 4 * A[i] ** m[i] / (24 - sum(k))
            out[0] += r * h
            out[i + 1] = q * h
        data[k] = out
    return data


def record(digest, values):
    digest.update((",".join(map(str, values)) + "\n").encode())


def rules(data, a):
    # Convert shifted monomial moments to the binomial basis. On each
    # allowable lower line evaluate the change of basis via interpolation.
    @cache
    def matrices(i, n):
        V = fmpq_mat([[(a[i] + 1 + j) ** d for j in range(n)] for d in range(n)])
        B = fmpq_mat([[comb(j, d) for j in range(n)] for d in range(n)])
        return B * V.inv(), B.inv()

    for phase in (0, 1):
        for i in range(3):
            out = {}
            for v in product(range(13), repeat=2):
                n = min(13, 24 - sum(v))
                if n == 0:
                    continue
                keys = [v[:i] + (q,) + v[i:] for q in range(n)]
                line = matrices(i, n)[phase] * fmpq_mat([data[k] for k in keys])
                out.update(zip(keys, line.tolist(), strict=True))
            assert len(out) == len(data)
            data = out
    return data


def main():
    cores = json.loads((ROOT / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ids = sorted(map(int, json.loads((ROOT / "cartan/core.json").read_text())["ranks"]))
    stars = sha256()
    controls = [list(map(F, [2, 3, 5]))]
    for g in ids:
        E = cores[g]["edges"]
        for vertex in range(10):
            omit, U0, a = delete(E, vertex)
            record(stars, [g, vertex, *omit, U0, *a])
            if vertex == 0:
                controls.append(a)
    values = sha256()
    weights = sha256()
    minors = []
    for a in controls:
        data = moments(a)
        for k in indices:
            record(values, data[k])
        w = rules(data, a)
        for k in indices:
            record(weights, w[k])
        minor = fmpq_mat(
            [data[k] for k in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
        ).det()
        assert minor < 0
        minors.append(minor)
    return dict(
        stars=140,
        star_sha256=stars.hexdigest(),
        tables=len(minors),
        moments=len(minors) * len(indices),
        moment_sha256=values.hexdigest(),
        rule_sha256=weights.hexdigest(),
        control_minor=str(minors[0]),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
