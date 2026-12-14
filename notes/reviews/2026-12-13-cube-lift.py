"""Reconstruct the cube reduction by successive labelled derivatives."""

from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, comb, prod
from pathlib import Path
from hashlib import sha256
import sys, json, gzip

folder = Path(__file__).resolve().parents[2] / "explore/circuit-general/bulk3-angular"
receipt = json.loads((folder / "cube_lift.json").read_text())
gamma = [0] + [factorial(i) for i in range(32)]
q = 8


def inputs():
    if len(sys.argv) > 1:
        with gzip.open(sys.argv[1], "rb") as file:
            for s in file:
                yield tuple(s[:12]), Q(s[12:].decode().strip())
        return
    sys.path.insert(0, str(folder))
    import path_bare

    obj, poly, raw = path_bare.stream(298)
    assert raw == receipt["source"]
    for i in range(len(poly)):
        yield tuple(1 + int(x) for x in poly.monomial(i)), Q(str(poly.coefficient(i)))


@cache
def raise_labeled(base, r):
    if not r:
        return ((base, 1),)
    ans = Counter()
    for b, f in raise_labeled(base, r - 1):
        for j, u in enumerate(b):
            ans[b[:j] + (u + 1,) + b[j + 1 :]] += f * u
    return tuple(ans.items())


def invert(d, H):
    other = 9 - H
    B = 2 if H == 4 else 0
    atoms = (2 - B, 1, 3, other)
    h = tuple(d[H][v] for v in atoms)
    r = -(d[H][6])
    assert sum(h) == 16 + r and min(h) > 0 and r >= 0
    cost = 0
    steps = []
    for hp, n in raise_labeled(h, r):
        U = tuple(d[6][v] + t - z for v, t, z in zip(atoms, h, hp)) + (d[6][B],)
        non = tuple(-u for u in U if u <= 0)
        assert len(non) in (1, 2) and sum(U) == 16 and U[3] <= 0
        if len(non) == 1:
            cost += comb(non[0] + 3, 3)
        else:
            a, b = non
            cost += sum(
                comb(a - j + 2, 2) * comb(b - j + 2, 2) for j in range(min(a, b) + 1)
            )
        steps.append((hp, n, U))
    return cost, steps, atoms + (B,), r


def path_key(g, H, F, V, W):
    def packed(E, U, A, B):
        slips = sorted(zip(E, U, A, B))
        return ((sum(E) - 16) // 2, E[3], (sum(A) - 16) // 2, A[3]) + sum(slips, ())

    row = min(packed(H, F, V, W), packed(V, W, H, F))
    return bytes(k + 32 for k in (g, *row))


def collect():
    path, star = Counter(), Counter()
    dig = sha256()
    n = 0
    paired = Counter()
    minimum = 8
    for w, c in inputs():
        n += 1
        dig.update(bytes(w) + str(c).encode() + b"\n")
        weight = c * prod(gamma[x] for x in w) * 21600
        assert weight.denominator == 1
        d = [[0] * 7 for _ in range(7)]
        for (x, y), v in zip(receipt["dual"], w):
            d[x][y] = d[y][x] = v
        for j in range(6):
            d[j][6] = d[6][j] = 16 - sum(d[j])
        assert all(sum(row) == 16 for row in d)
        _, steps, order, r = min((invert(d, H) for H in (4, 5)), key=lambda a: a[0])
        b = order[4]
        E = [[d[i][j] for j in order] for i in order]
        last = tuple(E[4][:3])
        for H, z, U in steps:
            pref = int(weight) * z
            if all(U[k] > 0 for k in (0, 1, 2, 4)):
                base = U[:3] + (U[-1],)
                for V, N in raise_labeled(base, -U[3]):
                    g = E[4][3] + base[3] - V[3]
                    F = tuple(E[3][j] + base[j] - V[j] for j in range(3))
                    assert sum(F) + H[3] + g == sum(last) + V[3] + g == 16
                    path[path_key(g, H, F, V, last)] += pref * N
                    for j in range(3):
                        u = F[j] + max(0, H[3] + H[j] - 8 - r)
                        v = last[j] + max(0, V[3] + V[j] - 8 + U[3])
                        minimum = min(minimum, 8 - u, 8 - v, 16 - u - v - g)
            else:
                good = [k for k in range(5) if U[k] > 0]
                p, t = [k for k in range(5) if U[k] <= 0]
                a, s = -U[p], -U[t]
                base = tuple(U[k] for k in good)
                for k in range(min(a, s) + 1):
                    sign = (-1) ** k * comb(a, k) * comb(s, k) * factorial(k)
                    Q0 = 8 + a + s - k
                    for v, M in raise_labeled(base, a - k):
                        for u, N in raise_labeled(v, s - k):
                            paired[k] += 1
                            edges = [row.copy() for row in E]

                            def bump(i, j, w):
                                edges[i][j] += w
                                edges[j][i] += w

                            bump(p, t, -k)
                            scale = Q(pref * sign * M * N, 1)
                            for j, h in enumerate(good):
                                bump(h, p, base[j] - v[j])
                                bump(h, t, v[j] - u[j])
                                bump(good[j - 1], good[j - 2], Q0 - u[j])
                                scale *= Q(gamma[Q0 - u[j]], gamma[u[j]])
                            B = tuple(edges[4][:4])
                            assert sum(B) == 16 and 0 < min(B) <= max(B) < 8
                            assert all(H[j] + sum(edges[j]) == 16 for j in range(4))
                            links = tuple(
                                edges[i][j] for i, j in combinations(range(4), 2)
                            )
                            star[H, B, links] += scale
    assert n == receipt["chains"] and minimum == receipt["minimum"]

    def test(tab, ref):
        digest = sha256()
        count = 0
        for k, v in sorted(tab.items()):
            if v:
                tag = tuple(z - 32 for z in k) if type(k) == bytes else k
                digest.update((str((tag, str(v))) + "\n").encode())
                count += 1
        val = dict(rows=count, sha256=digest.hexdigest())
        assert val == receipt[ref], (ref, val)
        return val

    return dict(
        input_sha256=dig.hexdigest(),
        chains=n,
        minimum=minimum,
        pairs=paired,
        paths=test(path, "paths"),
        products=test(star, "products"),
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
