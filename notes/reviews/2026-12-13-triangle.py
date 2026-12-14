"""Original edge times and full vertex-mean differentials versus the triangle grid."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from random import Random
from math import prod
import json, sys, subprocess
import numpy as np
from flint import nmod_mat

D = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/planar/triangle"
sys.path.insert(0, str(D))
import tri, numerator, square

sys.path.pop(0)
P = 1000003


def det(a):
    return int(nmod_mat(a.tolist(), P).det())


def inv(a):
    return np.array(nmod_mat(a.tolist(), P).inv().tolist(), dtype=int)


def points(T, t):
    E = tri.diags(T)
    i, j = np.array(E).T
    # Rows on interior vertices; directed edge j−i.
    row = np.vstack([np.zeros((3, 4), dtype=int), np.eye(4, dtype=int)])
    C = row[j] - row[i]
    X = np.zeros((7, 2), dtype=int)
    X[1, 0] = X[2, 1] = 1
    M = C.T @ (t[:, None] * C) % P
    U = det(M)
    assert U
    J = inv(M)
    X[3:] = J @ (C.T @ (t[:, None] * (X[i] - X[j])) % P) % P
    assert not np.any(C.T @ (t[:, None] * (X[i] - X[j])) % P)
    area = 0
    for a, b, c in T:
        h = det(np.array([X[b] - X[a], X[c] - X[a]]))
        area = (area + (U * h) ** 2) % P
    H = np.vstack([C.T * ((X[i] - X[j])[:, r]) for r in range(2)]) % P
    return E, C, U, J, area, H


def raw(state, t, pivot, T):
    E, C, U, J, area, H = state
    col = np.zeros(8, dtype=int)
    col[:4] = (t[pivot] * C[pivot]) % P
    Y = np.column_stack((col, H[:, :-1]))
    red, r = nmod_mat(Y.tolist(), P).rref()
    if r < 8:
        return 0
    active = [next(i for i, v in enumerate(row) if v) for row in red.tolist()]
    free = sorted(set(range(12)) - set(active))
    L = np.zeros((12, 4), dtype=int)
    L[free] = np.eye(4, dtype=int)
    L[active] = (-inv(Y[:, active]) @ Y[:, free]) % P
    assert not (Y @ L % P).any()
    dt = np.vstack((L[1:], np.zeros((1, 4), dtype=int)))
    dm = [C.T @ (row[:, None] * C) % P for row in dt.T]
    # Evaluate the Pfaffian of six two-forms by a wedge determinant.
    B = {}
    pairs = [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]
    for i, j in combinations(range(4), 2):
        k = dm[i] @ J % P @ dm[j] % P
        B[i, j] = (k - k.T) % P
    pf = 0
    for i, j, a, b in pairs:
        s = tri.sign((i, j, a, b))
        for k, l, u, v in pairs:
            z = tri.sign((k, l, u, v))
            pf += s * z * int(B[i, j][k, l] * B[a, b][u, v] + B[i, j][u, v] * B[a, b][k, l])
    change = tri.sign(free + active) * det(Y[:, active])
    return -tri.orientation(T) * change * pf * pow(U, 3, P) * pow(int(t[-1]), -1, P) % P


def grouped(T, t, E, G):
    original = tri.diags(T)
    times = []
    shares = [1]
    pivots = {}
    for l, ((_, j), g) in enumerate(zip(E, G)):
        ids = [original.index((i, j)) for i in g]
        R = sum(int(t[i]) for i in ids)
        f = [int(t[i]) * pow(R, -1, P) % P for i in ids]
        if 1 in g:
            pivots[l] = (ids[g.index(1)], f[g.index(1)])
        times.append(R)
        shares.extend(f[1:])
    return times, shares, pivots


def grid(line, p, t, f):
    z = list(map(int, line.split()))
    acc = 0
    for k in range(0, len(z) - 6, 6):
        m, v = z[k + 4 : k + 6]
        v *= prod(f[i] for i in z[k : k + 4])
        degree = 10
        for i, a in enumerate(t):
            if i != p:
                m, j = divmod(m, 3)
                degree -= j
                v *= a**j
        assert not m and 0 <= degree <= 3
        acc += v * t[p] ** degree
    return acc % P


def low():
    # Four independent beta variables after splitting the min at x/(x+y)=t.
    from flint import fmpz_mpoly_ctx

    z, t, s, k = fmpz_mpoly_ctx.get(("z", "t", "s", "k")).gens()
    areas = [
        (1 - z) * t * s,
        (1 - z) * (1 - t * s),
        z * k,
        z * (1 - k) * t,
        z * (1 - k) * (1 - t),
    ]
    assert sum(areas) == 1
    S = sum(d * d for d in areas)
    L = sum(d**4 for d in areas)

    def beta(p, q, n):
        return prod(F(p + 2 * i, p + q + 2 * i) for i in range(n))

    def integrate(poly):
        return (
            -sum(
                int(v) * beta(2, 5, i) * beta(4, 2, j) * beta(3, 2, l) * beta(1, 5, r)
                for (i, j, l, r), v in poly.to_dict().items()
            )
            / 20
        )

    t2 = [-F(1, 20), integrate(S), integrate(L), integrate(S * S - L) / 2]
    data = json.loads((D / "low.json").read_text())
    for label, v in zip(("two_one", "two_square", "two_four", "two_pair"), t2):
        assert F(data[label]) == v

    def terms(path):
        return list(map(F, json.loads((D / path).read_text())["total"]))

    a2 = t2[0] / 2
    a4 = [(v + a2 * t2[1] * (j == 0)) / 4 for j, v in enumerate(terms("periods.json"))]
    top = [
        (a2 * v + a4[j] * t2[2] + a2 * a2 * t2[3] * (j == 0)) / 6
        - a4[j] / 8
        + (a2 / 384 - F(1, 46080)) * (j == 0)
        for j, v in enumerate(terms("periods2.json"))
    ]
    assert list(map(F, data["k6_minus_T6_over_six"])) == top
    return dict(two=list(map(str, t2)), known=list(map(str, top)))


def check():
    control = list(numerator.pivoted())
    with TemporaryDirectory() as d:
        exe = Path(d) / "formal"
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-ftrapv", str(D / "numerator.cpp"), "-o", str(exe)],
            check=True,
        )
        data = "".join(" ".join(map(str, v[-1])) + "\n" for v in control)
        lines = subprocess.check_output([exe, "formal"], input=data, text=True).splitlines()
    grids = {(k, p): line for (k, p, *_), line in zip(control, lines, strict=True)}
    samples = active = areas = 0
    digest = sha256()
    random = Random(7729)
    for k, T in enumerate(tri.tri(4)):
        E, G = numerator.data(T)
        H = None
        for _ in range(3):
            t = np.array([random.randint(4, 8888) for i in range(12)])
            st = points(T, t)
            totals, shares, piv = grouped(T, t, E, G)
            for p, (idx, fp) in piv.items():
                expected = grid(grids.get((k, p), "0 0 0 0 -1 0"), p, totals, shares) * fp % P
                value = raw(st, t, idx, T)
                assert value == expected, (k, p, value, expected)
                samples += 1
                active += bool(value)
                if value:
                    if H is None:
                        H = square.square(T, E, G).to_dict()
                    coords = totals + shares[1:]
                    target = (
                        sum(
                            int(v) * prod(pow(i, int(j), P) for i, j in zip(coords, h))
                            for h, v in H.items()
                        )
                        % P
                    )
                    assert target == st[4]
                    areas += 1
                digest.update(f"{k} {p} {value} {st[4]}\n".encode())
    return dict(
        low=low(), samples=samples, nonzero=active, decorations=areas, digest=digest.hexdigest()
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
