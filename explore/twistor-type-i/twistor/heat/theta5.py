"""Five-site open theta coefficients via a transport shift and Gaussian differentiation."""

from fractions import Fraction as Q
from itertools import product
import json
from math import prod, factorial
from flint import fmpq_mpoly_ctx
from theta6 import wedge, sc, det, add


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def line(u, v, h, c, w):
    forms = []
    for i in range(3):
        e = {1 << (3 * v + i): 1} if v >= 0 else {}
        if u >= 0:
            e[1 << (3 * u + i)] = -1
        e[1 << 12] = h * c[i]
        forms.append(e)
    if w is None:
        return wedge(forms[0], wedge(forms[1], forms[2]))
    out = {}
    for i, s in enumerate(w):
        for b, x in wedge(forms[(i + 1) % 3], forms[(i + 2) % 3]).items():
            out[b] = out.get(b, 0) + s * x
    return {b: x for b, x in out.items() if x}


def J(shape, k, z, c):
    if shape == (1, 1, 4):
        return [0, 0, 0]
    if shape == (1, 2, 3):
        return [
            det(k[0], z, c) * det(k[1], k[2], z),
            -det(k[0], z, c) * det(k[1], k[2], z),
            0,
        ]
    a, b, d = k
    p = det(a, d, z) * det(b, z, c)
    q = det(a, b, z) * det(d, z, c)
    return [p - q, -p, q]


def check(shape, X, c):
    edges = []
    u = 0
    for i, n in enumerate(shape):
        path = [-1, *range(u, u + n - 1), 3]
        u += n - 1
        for v, w in zip(path, path[1:]):
            edges.append((i, v, w, add(X[w], sc(-1, X[v]))))
    assert u == 3
    target = J(shape, X[:3], X[3], c)
    for shift, mark in product(range(6), repeat=2):
        forms = {0: 1}
        for e, (i, a, b, w) in enumerate(edges):
            forms = wedge(forms, line(a, b, e == shift, c, None if e == mark else w))
        assert forms.get((1 << 13) - 1, 0) == target[edges[shift][0]], (
            shape,
            shift,
            mark,
            target,
            forms.get((1 << 13) - 1, 0),
        )
    return target


def moment(shape, k, dirs, c, checkvals):
    if shape == (1, 1, 4):
        return [Q(0)] * 8
    R = fmpq_mpoly_ctx.get(list("abcdefghi"))
    x = R.gens()[:3]
    y = R.gens()[3:]
    paths = []
    f = []
    j = 0
    b = 0
    for i, n in enumerate(shape):
        ks = k[j : j + n - 1]
        v = [add((0, 0, 0), *ks[a:]) for a in range(n)]
        y0 = y[b : b + n]
        m = add(*(sc(u, a) for u, a in zip(y0, v)))
        paths.append((v, m, y0, j))
        j += n - 1
        b += n
    H = add(k[3], *(p[1] for p in paths))
    Z = sc(2, H)
    for i, (v, m, y0, j) in enumerate(paths):
        w = [add(a, sc(-1, m), sc(x[i], H)) for a in v]
        for a, b in zip(w, w[1:]):
            f.append((i, dot(dirs[len(f)], add(a, b)) / 2))

    def integrate(p, i):
        result = Q(0)
        for exp, coef in p.to_dict().items():
            v = Q(int(coef.p), int(coef.q))
            h = 0
            for params in [
                (4 - n - int(i == l) for l, n in enumerate(shape)),
                *[(1,) * n for n in shape],
            ]:
                a = [b + int(exp[h + l]) for l, b in enumerate(params)]
                v *= Q(prod(factorial(t - 1) for t in a), factorial(sum(a) - 1))
                h += len(a)
            result += v
        return result / 8

    total = [Q(0)] * 8
    direct = [Q(0)] * 8
    vals, expectedraw = checkvals
    from flint import fmpq

    atpoint = [fmpq(v.numerator, v.denominator) for v in vals]
    for i, n in enumerate(shape):
        if n != 2:
            continue
        _, _, (a, b), j = paths[i]
        u = k[j]
        g = J(shape, k[:3], Z, c)[i]
        der = (
            a
            * b
            * (
                J(shape, k[:3], add(Z, u), c)[i]
                - J(shape, k[:3], add(Z, sc(-1, u)), c)[i]
            )
        )
        corrections = [
            dot(
                dirs[l],
                add(
                    sc(a * b * (x[h] + int(h == i)), u),
                    sc(int(h == i) * x[i] * (a - b) / 2, Z),
                ),
            )
            for l, (h, w) in enumerate(f)
        ]
        for mask in range(8):

            def prodmask(excl=None):
                return prod(
                    w for l, (h, w) in enumerate(f) if mask >> l & 1 and l != excl
                )

            q = der * prodmask() + g * sum(
                x0 * prodmask(l) for l, x0 in enumerate(corrections) if mask >> l & 1
            )
            total[mask] += integrate(q, i)
            z = q(*atpoint)
            direct[mask] += Q(int(z.p), int(z.q)) / vals[i]
    if shape == (2, 2, 2):
        expected = Q(det(*k[:3]) * det(add(*k[:3]), k[3], c), 288)
    else:
        expected = Q(
            -det(*k[:3]) * det(k[0], add(sc(3, k[3]), k[1], sc(2, k[2])), c), 864
        )
    assert direct == expectedraw, (shape, direct, expectedraw)
    assert total[0] == expected, (shape, total[0], expected)
    return total


from math import comb


def direct(shape, k, dirs, c, t):
    # Independent Gaussian means and covariance on all unfixed vertices.
    from sympy import Matrix, diag

    edges = []
    u = 0
    groups = []
    for i, n in enumerate(shape):
        path = [4, *range(u, u + n - 1), 3]
        u += n - 1
        groups.append(t[len(edges) : len(edges) + n])
        for v, w in zip(path, path[1:]):
            edges.append((i, v, w))
    D = Matrix([[int(v == j) - int(u == j) for j in range(4)] for i, u, v in edges])
    P = Matrix([[int(v == j) + int(u == j) for j in range(4)] for i, u, v in edges])
    inv = (D.T * diag(*(Q(1, a) for a in t)) * D).inv()
    L = [[Q(z) for z in row] for row in (P * inv).tolist()]
    X = [[Q(z) for z in row] for row in (2 * inv * Matrix(k)).tolist()] + [[Q(0)] * 3]
    for a in L:
        a.append(Q(0))

    def values(X):
        s = [add(X[v], sc(-1, X[u])) for _, u, v in edges]
        f = []
        extra = []
        for label, direction in enumerate(dirs):
            prev = next(i for i, (_, u, v) in enumerate(edges) if v == label)
            after = next(i for i, (_, u, v) in enumerate(edges) if u == label)
            f.append(
                dot(
                    direction,
                    add(
                        sc(Q(1, 4 * t[prev]), s[prev]), sc(Q(1, 4 * t[after]), s[after])
                    ),
                )
            )
            extra.append((prev, after))
        return s, f, extra

    s, f, extra = values(X)
    J0 = check(shape, X, c)

    def fp(fp, mask, skip=None):
        return prod(v for i, v in enumerate(fp) if mask >> i & 1 and i != skip)

    result = [Q(0)] * 8
    for e, (i, u, v) in enumerate(edges):
        # Wick contraction of -(y_v+y_u)·bar(delta_e)/2.
        for mask in range(8):
            result[mask] -= 3 * (L[e][v] - L[e][u]) * J0[i] * fp(f, mask)
        # Exact forward-difference derivative on degree at most eight.
        for d in range(1, 9):
            Xt = [add(a, sc(d * z, s[e])) for a, z in zip(X, L[e])]
            Jt = J(shape, Xt[:3], Xt[3], c)[i]
            ft = values(Xt)[1]
            for mask in range(8):
                result[mask] += Q((-1) ** d * comb(8, d), d) * (
                    Jt * fp(ft, mask) - J0[i] * fp(f, mask)
                )
        for l, (prev, after) in enumerate(extra):
            m = (int(e == prev) - int(e == after)) * dot(dirs[l], s[e]) / 4
            for mask in range(8):
                if mask >> l & 1:
                    result[mask] += m * J0[i] * fp(f, mask, l)
    invs = [Q(1, sum(g)) for g in groups]
    a = [s / sum(invs) for s in invs]
    y = [Q(h, sum(g)) for g in groups for h in g]
    r = 1 / sum(invs)
    # Input has reciprocal sum one.
    assert r == 1
    factor = prod(y) * prod((2 / i) ** (n - 1) for i, n in zip(a, shape))
    return a + y, [f / factor for f in result]


def run():
    samples = []
    for k, c, U in [
        (
            [(1, 2, 4), (2, -2, 1), (3, 0, 2), (-2, -1, 5)],
            (1, 3, -1),
            [(2, -1, 3), (1, 2, 4), (-1, 5, 1)],
        ),
        (
            [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 3)],
            (1, 1, 1),
            [(1, 2, 1), (0, 2, -1), (0, 0, 1)],
        ),
    ]:
        rows = []
        for shape in [(1, 1, 4), (1, 2, 3), (2, 2, 2)]:
            t = [2, 3, 5, 7, 11, 13]
            norm = sum(
                Q(1, sum(t[sum(shape[:i]) : sum(shape[: i + 1])])) for i in range(3)
            )
            t = [norm * v for v in t]
            vals, raw = direct(shape, k, U, c, t)
            if shape == (1, 1, 4):
                assert not any(raw)
            rows.append(
                dict(
                    shape=shape,
                    times=list(map(str, t)),
                    masks=list(map(str, moment(shape, k, U, c, (vals, raw)))),
                    checks=list(map(str, raw)),
                )
            )
        samples.append(dict(k=k, directions=U, theta=c, rows=rows))
    return samples


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
