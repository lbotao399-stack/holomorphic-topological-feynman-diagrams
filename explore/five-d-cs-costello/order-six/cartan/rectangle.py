"""Degree-four Schur rectangles at sixth order."""

from fractions import Fraction as Q
from itertools import product
import networkx as nx
from math import lcm
from hashlib import sha256
import json
import disk_map as dm
from moving_sign import cleared


def vertices(T):
    E = dm.tri.diags(T)
    G = nx.Graph(E + [(0, 1), (0, 2), (1, 2)])
    for j in range(3, 9):
        if G.degree(j) != 4:
            continue
        N = sorted(G[j])
        v = 1 if 1 in N else N[0]
        a, b = sorted(set(N) & set(G[v]))
        w = next(k for k in N if k not in (a, b, v))
        assert not G.has_edge(w, v) and not G.has_edge(a, b)
        yield j, [v, a, w, b]


def coefficients(T, j, N, t):
    E = dm.tri.diags(T)
    idx = lambda a, b: E.index(tuple(sorted((a, b)))) if max(a, b) > 2 else None
    spokes = [idx(j, k) for k in N]
    sides = [idx(a, b) for a, b in zip(N, N[1:] + N[:1])]
    h = [t[i] for i in spokes]
    r = sum(h)

    def mul(i, j):
        return Q(h[i] * h[j], r)

    a, b = mul(0, 2), mul(1, 3)
    v = [mul(k, (k + 1) % 4) for k in range(4)]
    lower = lambda k: v[k] / (t[sides[k]] + v[k]) if sides[k] != None else Q(0)
    upper = lambda k: 1 + t[sides[k]] / v[k] if sides[k] != None else None
    z, w = [lower(2), upper(0)], [lower(1), upper(3)]

    def f(x, y):
        h0 = [h[0] * x * y, h[1] * x / y, h[2] / (x * y), h[3] * y / x]
        r0 = sum(h0)
        tt = list(t)
        for k, u in enumerate(spokes):
            tt[u] = h0[k] * r0 / r
        for k, u in enumerate(sides):
            if u is not None:
                tt[u] += v[k] - h0[k] * h0[(k + 1) % 4] / r
        if not tt[-1]:
            return None
        d = lcm(*(a.denominator for a in tt))
        return Q(cleared(T, [int(c * d) for c in tt]), d**27) * (r / r0) ** 8

    for x in map(Q, (2, 3, 5, 7)):
        t0 = f(Q(1), Q(1))
        t1 = f(x, Q(1))
        t2 = f(Q(1), x)
        t3 = f(x, x)
        if None not in (t1, t2, t3):
            break
    else:
        raise ValueError
    s = x * x - 1
    p = (t1 - t0) / s
    q = (t2 - t0) / s
    c = (t3 + t0 - t1 - t2) / s**2
    test = Q(7, 5)
    while f(test, test) is None:
        test += 1
    assert f(test, test) == t0 + (p + q) * (test**2 - 1) + c * (test**2 - 1) ** 2
    assert N[0] == 1 or p == q == c == 0
    return t0, p, q, c, z, w, a, b, v


def corners(T, j, N, t, sg):
    t0, p, q, c, z, w, a, b, v = coefficients(T, j, N, t)
    assert t0 * sg > 0

    def bound(k, x):
        return 3 * (x[0] + max(a, b) / v[k])

    def wt(x):
        return (1, x - 1) if x != None else (0, 1)

    def val(x, y):
        i, X = wt(x)
        l, Y = wt(y)
        return i * l * t0 + p * X * l + q * Y * i + c * X * Y

    for mode in (0, 1, 2):
        Z, W = list(z), list(w)
        if mode == 1:
            Z[1] = min(Z[1] or bound(0, z), bound(0, z))
        if mode == 2:
            W[1] = min(W[1] or bound(3, w), bound(3, w))
        values = [sg * val(x, y) for x, y in product(Z, W)]
        if min(values) >= 0 and max(values) > 0:
            return mode, values
    assert sg * c <= 0 and sg * (p - c) <= 0 and sg * (q - c) <= 0
    U, V = bound(0, z), bound(3, w)
    lo = sg * val(U, V)
    assert lo > 0
    return 3, [lo]


def main():
    inputs = dm.receipt("rectangle_inputs")
    classes = dm.receipt("signs")["classes"]
    common = dm.receipt("../planar/triangle/moving_sign_inputs")["corner"]
    disks = dm.tri.tri(6)
    seen = set()
    rows = []
    modes = [0] * 4
    all_deg = 0
    examples = {}
    digest = sha256()
    for k, g in dm.receipt("disk_map")["classes"].items():
        if g["cut"] != "irreducible":
            continue
        for i in g["disks"]:
            T = disks[i]
            for j, N in vertices(T):
                all_deg += 1
                if i in (1620, 1069) and j in (6, 5):
                    f, p, q, c, z, w, a, b, v = coefficients(T, j, N, [1] * 18)
                    assert z == w == [Q(1, 5), Q(5)] and a == b == Q(1, 4)
                    examples[i] = [str(x) for x in (f, p, q, c)]
                if i not in classes[k].get("changing", []):
                    tt = list(range(1, 19))
                    f, p, q, c, *_ = coefficients(T, j, N, tt)
                    assert (f > 0) == (i in classes[k].get("positive", [])) and f
                    digest.update(f"{i} {j} {f} {p} {q} {c}\n".encode())
                    continue
                key = f"{i} {j}"
                if N[0] == 1:
                    seen.add(key)
                    hits = inputs[key]
                else:
                    hits = common[str(i)]
                codes = []
                for t, sg in zip(hits, (-1, 1), strict=True):
                    mode, values = corners(T, j, N, t, sg)
                    digest.update(
                        f"{i} {j} {sg} ".encode()
                        + (" ".join(map(str, values)) + "\n").encode()
                    )
                    modes[mode] += 1
                    codes.append(mode)
                rows.append([i, j, *codes])
    assert len(rows) == 67 and seen == set(inputs)
    return dict(
        all_degree_four=all_deg,
        examples=examples,
        cases=rows,
        modes=modes,
        sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
