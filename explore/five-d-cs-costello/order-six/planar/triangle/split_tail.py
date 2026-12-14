"""Check all split orientations and the signed binomial pushforward."""

from tri import tri, diags, star, key, chord, orientation, sign
from flint import fmpq as Q, fmpq_mat as M
from math import comb, prod
from itertools import product
import json


def split(T, a, b):
    adj = {t[(t.index(3) + 1) % 3]: t[(t.index(3) + 2) % 3] for t in T if 3 in t}
    path = [a]
    while path[-1] != b:
        path.append(adj[path[-1]])

    def j(i):
        return i + int(i >= 4)

    def app(t):
        v = 3 in t and t[(t.index(3) + 1) % 3] in path[:-1]
        return tuple(4 if i == 3 and v else j(i) for i in t)

    U = key([app(t) for t in T] + [(3, j(a), 4), (3, 4, j(b))])

    def E(e):
        k, l = e
        if k == 3 and l in path[1:-1]:
            return chord((4, j(l)))
        if l == 3 and k in path[1:-1]:
            return chord((j(k), 4))
        return chord((j(k), j(l)))

    edges = [E(e) for e in diags(T)] + [(3, 4), chord((4, j(a))), chord((4, j(b)))]
    new = diags(U)
    s = orientation(T) * orientation(U) * sign([new.index(e) for e in edges])
    return s, U, edges


def orientations(n):
    count = 0
    for T in tri(n):
        adj = [i + j - 3 for i, j in diags(T) if 3 in (i, j)]
        for a in adj:
            for b in adj:
                if a != b:
                    s, _, _ = split(T, a, b)
                    assert s == (-1) ** n
                    count += 1
    return count


def scale(a, v):
    return [a * x for x in v]


def add(*vs):
    return [sum(v) for v in zip(*vs, strict=True)]


def ratio(a, v):
    return scale(Q(1) / a, v)


def det(*vs):
    return M([list(x) for x in vs]).det()


def setup(h):
    T = star(((0, 1, 2),), (0, 1, 2), 3)
    for i in range(4, h + 2):
        T = star(T, next(t for t in T if 0 in t and 3 in t and i - 1 in t), i)
    return coordinates(h, T)


def coordinates(h, T):
    edges = diags(T)
    w = {e: Q(1 + (7 * k + 3 * k * k) % 17) for k, e in enumerate(edges)}
    n = h - 1
    Y = [(Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1))]
    A = M(n, n)
    b = M(n, 2)
    for (i, j), t in w.items():
        A[j - 3, j - 3] += t
        if i < 3:
            for d in range(2):
                b[j - 3, d] += t * Y[i][d]
        else:
            A[i - 3, i - 3] += t
            A[i - 3, j - 3] -= t
            A[j - 3, i - 3] -= t
    Y.extend(A.solve(b).tolist())
    # Tangent coordinates with the last coordinate g.
    R = M(
        [
            [Y[i][d] - Y[a + b - i][d] if i in (a, b) else Q(0) for a, b in edges]
            for i in range(3, h + 2)
            for d in range(2)
        ]
    )
    P, r = R.rref()
    assert r == 2 * n
    pivots = [next(j for j in range(3 * n) if P[i, j]) for i in range(r)]
    free = [j for j in range(3 * n) if j not in pivots]
    dx = []
    for i in range(3 * n):
        row = [-P[pivots.index(i), j] if i in pivots else Q(int(i == j)) for j in free]
        dx.append(row + [Q(0)])
    assert R * M(dx) == M(2 * n, h)
    return T, Y, w, dict(zip(edges, dx, strict=True))


def test(h, mode):
    T, Y, w, dw = setup(h)
    g = Q(5, 2)
    dg = [Q(0)] * (h - 1) + [Q(1)]
    adj = {t[(t.index(3) + 1) % 3]: t[(t.index(3) + 2) % 3] for t in T if 3 in t}
    I = [0]
    while adj[I[-1]] != 0:
        I.append(adj[I[-1]])
    rows = list(range(4, h + 2))
    assert len(I) == h + 1
    N = {i: 0 if i < 3 else 1 + 2 * int(i == 4 and mode > 0) for i in I}
    B = {}
    y = {}
    r = {}
    for i in I:
        e = chord((3, i))
        B[i] = add(ratio(w[e], dw[e]), scale(-1, ratio(g, dg)))
        y[i] = w[e] / g
        r[i] = scale(y[i], add(Y[i], scale(-1, Y[3])))
    assert add(*r.values()) == [0, 0]
    D, E = Q(1), Q(3)
    dc = scale(-(D + E) / g**2, dg)
    L = sum(y.values())
    dL = add(*(scale(y[i], B[i]) for i in I))
    S = scale(
        Q(1, 2), add(scale(-1, dc), scale(-1, dL), *(scale(N[i], B[i]) for i in I))
    )
    R = []
    for i in rows:
        support = {(3, i): N[i]}
        if mode == 2 and i in (4, 5):
            support[4, 5] = 2
        m = Q(i) + sum(t for e, t in w.items() if i in e)
        dm = add(*(v for e, v in dw.items() if i in e))
        R.append(
            scale(
                Q(1, 2),
                add(
                    scale(-sum(support.values()), ratio(m, dm)),
                    *(scale(k, ratio(w[e], dw[e])) for e, k in support.items())
                ),
            )
        )
    A = Q(0)
    dA = scale(0, dg)
    for a, i in enumerate(I):
        for j in I[a + 1 :]:
            z = det(r[i], r[j])
            A += z
            dA = add(dA, scale(z, add(B[i], B[j])))
    assert A > 0
    closed = det(S, add(scale(A, dc), scale(sum(N.values()) - L, dA)), *R) / 2
    for k, i in enumerate(rows):
        R1 = R[:]
        R1[k] = dA
        closed += Q(N[i], 4) * (det(dA, B[i], *R) + det(S, B[i], *R1))
    assert closed

    def extend(v):
        return list(v) + [Q(0), Q(0)]

    def sample(a, b, aa, bb):
        x = {
            i: Q(int(0 < (k - a) % len(I) < (b - a) % len(I))) for k, i in enumerate(I)
        }
        x[I[a]] = 1 - aa
        x[I[b]] = bb
        dx = {i: [Q(0)] * h + [-int(j == a), int(j == b)] for j, i in enumerate(I)}
        dz = [
            add(*(scale(r[i][k], add(dx[i], scale(x[i], extend(B[i])))) for i in I))
            for k in (0, 1)
        ]
        opts = [range(N[i] + 1) if 0 < x[i] < 1 else [int(x[i] * N[i])] for i in rows]
        out = Q(0)
        for occ in product(*opts):
            j = dict(zip(rows, occ, strict=True))
            weight = prod(
                comb(N[i], k) * x[i] ** k * (1 - x[i]) ** (N[i] - k)
                for i, k in j.items()
            )
            U = extend(scale(D / g**2, dg))
            V = extend(scale(E / g**2, dg))
            raw = {}
            for i in I:
                dvi = add(scale(x[i], extend(B[i])), dx[i])
                dui = add(scale(1 - x[i], extend(B[i])), scale(-1, dx[i]))
                U = add(U, scale(-y[i], dui))
                V = add(V, scale(-y[i], dvi))
                if i < 3:
                    continue
                drow = extend(R[i - 4])
                if j[i]:
                    V = add(V, scale(j[i] / x[i], dvi))
                    drow = add(drow, scale(j[i] / (2 * x[i]), dx[i]))
                if N[i] > j[i]:
                    U = add(U, scale((N[i] - j[i]) / (1 - x[i]), dui))
                    drow = add(drow, scale((j[i] - N[i]) / (2 * (1 - x[i])), dx[i]))
                raw[i] = drow
            out += weight * det(U, V, *(raw[i] for i in rows), *dz) / 4
        return out

    nodes = [(Q(1, 5), 11), (Q(2, 5), 1), (Q(3, 5), 1), (Q(4, 5), 11)]
    assert all(sum(w * z**k for z, w in nodes) / 24 == Q(1, k + 1) for k in range(4))
    check = (
        sum(
            a * b * sample(i, j, s, t)
            for i in range(len(I))
            for j in range(len(I))
            if i != j
            for s, a in nodes
            for t, b in nodes
        )
        / 24**2
    )
    assert check == closed, (h, mode, check, closed)
    return str(closed)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                splits=[orientations(n) for n in range(1, 6)],
                coefficients=[
                    test(h, m) for h in (2, 4, 6) for m in (range(3) if h > 2 else [0])
                ],
            ),
            indent=2,
        )
    )
