"""All second-curvature theta marks, in two independent coordinate systems."""

from math import prod, factorial
from itertools import product
from fractions import Fraction as Q
from flint import fmpq_mpoly_ctx, fmpq
from sympy import Matrix, diag
from theta6 import wedge, sc, det, add
import json


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def asfrac(q):
    return Q(int(q.p), int(q.q))


def graph(shape):
    edges = []
    j = 0
    for n in shape:
        path = [3, *range(j, j + n - 1), 2]
        j += n - 1
        edges.extend(zip(path, path[1:]))
    return edges


def raw(shape, k, U, c, times):
    """Grounded gauge, two holomorphic shifts and the full Wick exponential."""
    edges = graph(shape)
    D = Matrix([[int(v == i) - int(u == i) for i in range(3)] for u, v in edges])
    Y = diag(*(1 / t for t in times))
    M = (D.T * Y * D).inv()
    Q2 = M * 2
    N = -M * D.T * Y
    bar = Q2 * Matrix(k)
    times = [fmpq(t.numerator, t.denominator) for t in times]

    def line(a, b, h, w):
        forms = []
        for i in range(3):
            row = {}
            if b != 3:
                row[1 << (3 * b + i)] = 1
            if a != 3:
                row[1 << (3 * a + i)] = -1
            if i != c:
                row[1 << (9 + (i - c - 1) % 3)] = h
            forms.append(row)
        if w is None:
            return wedge(forms[0], wedge(forms[1], forms[2]))
        result = {}
        for j in range(3):
            for m, f in wedge(forms[(j + 1) % 3], forms[(j + 2) % 3]).items():
                result[m] = result.get(m, 0) + f * w[j]
        return result

    P = fmpq_mpoly_ctx.get([f"x{i}" for i in range(25)])
    vals = P.gens()
    functions = vals[0:5]
    z = [vals[5 + 3 * i : 8 + 3 * i] for i in range(3)] + [(0,) * 3]
    b = [vals[14 + 3 * i : 17 + 3 * i] for i in range(3)] + [(0,) * 3]
    shifts = vals[-2:]
    zero = P.constant(0)
    s = [add(b[v], sc(-1, b[u])) for u, v in edges]
    forms = []
    for mark in range(5):
        block = {0: P.constant(1)}
        for i, (u, v) in enumerate(edges):
            block = wedge(block, line(u, v, functions[i], None if i == mark else s[i]))
        forms.append(block.get(2047, zero))
    assert all(f == forms[0] for f in forms)

    def offset(j, s):
        return sc(shifts[j] * s / 2, U[j]) if j < 2 else (zero,) * 3

    phi = []
    variance = []
    delta = []
    for t, (u, v), g in zip(times, edges, s):
        a = add(z[u], offset(u, 1))
        d = add(z[v], offset(v, -1))
        phi.append(-dot(add(a, d), g) / 2)
        variance.append(-t * (dot(add(d, sc(-1, a)), g) + 4 * t) / 3)
        delta.append(add(offset(v, -1), sc(-1, offset(u, 1))))
    q = forms[0].compose(*phi, *vals[5:])
    for i, h in enumerate(variance):
        q += h * forms[0].derivative(i).derivative(i) / 2

    def wick(p):
        return sum(
            fmpq(int(Q2[i, j].p), int(Q2[i, j].q))
            * p.derivative(5 + 3 * i + u).derivative(14 + 3 * j + u)
            for i, j, u in product(range(3), repeat=3)
        )

    w = wick(q)
    q += w + wick(w) / 2

    def fq(x):
        return fmpq(int(x.p), int(x.q))

    centre = [
        sum(fq(N[i, e]) * delta[e][j] for e in range(5))
        for i, j in product(range(3), repeat=2)
    ]
    shifted = [P.constant(fq(bar[i, j])) for i, j in product(range(3), repeat=2)]
    newvals = (*functions, *centre, *shifted, *shifts)
    q = q.compose(*newvals)
    exponent = sum(-dot(v, g) / (2 * t) for t, v, g in zip(times, delta, s)).compose(
        *newvals
    )
    q *= 1 + exponent + exponent**2 / 2
    return [
        asfrac(q.to_dict().get((0,) * 23 + (i % 2, i // 2), fmpq(0))) for i in range(4)
    ]


def projective(shape, k, U, c):
    R = fmpq_mpoly_ctx.get([f"t{j}" for j in range(14)])
    x = R.gens()[:3]
    S = R.gens()[3:6]
    y = R.gens()[6:11]
    h, a, b = R.gens()[11:]
    if shape == (1, 1, 3):
        m = add(sc(y[2], k[0]), sc(y[2] + y[3], k[1]))
    else:
        m = add(sc(y[1], k[0]), sc(y[3], k[1]))
    Z = sc(2, add(k[2], m))

    def base(Z, mask):
        if shape == (1, 1, 3):
            v = [add(k[0], k[1]), k[1], (0,) * 3]
            currents = [add(t, sc(-1, m), sc(x[2] / 2, Z)) for t in v]
            f = [dot(U[i], add(currents[i], currents[i + 1])) / 2 for i in range(2)]
        else:
            f = [
                dot(
                    U[i],
                    add(
                        sc(x[i + 1] / 2, Z), sc((y[2 * i + 2] - y[2 * i + 1]) / 2, k[i])
                    ),
                )
                for i in range(2)
            ]
        return det(k[0], k[1], Z) * Z[c] * prod(f[i] for i in range(2) if mask >> i & 1)

    def coeff(p, j):
        return p.derivative(j).subs({j: 0})

    ans = []
    for mask in range(4):
        F = base(sc(1 + h, Z), mask)
        N = 3 * F.subs({11: 0}) + coeff(F, 11)
        if shape == (1, 1, 3):
            ans.append(
                -(2 * (S[0] + S[1]) * N + 4 * (S[0] ** 2 + S[1] ** 2) * F.subs({11: 0}))
                / 3
            )
        else:
            q = [2 * S[i + 1] * y[2 * i + 1] * y[2 * i + 2] for i in range(2)]
            delta = [(y[2 * i + 2] - y[2 * i + 1]) / 2 for i in range(2)]
            Q = add(Z, sc(a * q[0], k[0]), sc(b * q[1], k[1]))
            F0 = Q[c] * det(k[0], k[1], Z)
            for i, j in ((0, 1), (1, 0)):
                if mask >> i & 1:
                    t = [a, b][i]
                    K = add(k[i], sc(-t / 2, Z), sc(-a * b * q[j] / 2, k[j]))
                    f = add(
                        sc((x[i + 1] - delta[i] * t) / 2, Q),
                        sc(delta[i] + t * q[i] / 2, K),
                    )
                    F0 *= dot(U[i], f)
            ans.append(
                (2 * S[0] * N + 4 * S[0] ** 2 * F.subs({11: 0})) / 3
                - coeff(coeff(F0, 12), 13)
            )
    return ans


def integrate(shape, poly):
    def simplex(exponents):
        assert min(exponents) >= 0
        return Q(
            prod(factorial(i) for i in exponents),
            factorial(sum(exponents) + len(exponents) - 1),
        )

    result = Q(0)
    for mon, val in poly.to_dict().items():
        a = [int(p) for p in mon]
        v = asfrac(val) * simplex(
            [3 - n + a[i] - a[i + 3] for i, n in enumerate(shape)]
        )
        h = 6
        for n in shape:
            v *= simplex(a[h : h + n])
            h += n
        assert not any(a[h:])
        result += v
    return result / 16


def tensor():
    """Extract determinant times one exterior index and up to two vector pairings."""
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    rows = {}
    for shape in ((1, 1, 3), (1, 2, 2)):
        key = "".join(map(str, shape))
        records = [[] for _ in range(4)]
        for c, i, j in product(range(3), repeat=3):
            pp = projective(shape, basis, [basis[i], basis[j]], c)
            for mask, p in enumerate(pp):
                if (mask & 1 or not i) and (mask & 2 or not j):
                    records[mask].append(str(integrate(shape, p)))
        assert list(map(len, records)) == [3, 9, 9, 27]
        rows[key] = records
    return rows


def color():
    """Contract both endpoint brackets directly in the defining trace."""
    from itertools import combinations

    basis = list(combinations(range(8), 2))

    def matrix(pair):
        a, b = pair
        return Matrix(8, 8, lambda i, j: int((i, j) == (a, b)) - int((i, j) == (b, a)))

    M = [matrix(t) for t in basis]
    f = {}
    for i, j in product(range(28), repeat=2):
        b = M[i] * M[j] - M[j] * M[i]
        for k, (a, c) in enumerate(basis):
            if b[a, c]:
                f[i, j, k] = -2 * int(b[a, c])

    # The five paired inverse metrics give (−1/2)^5. Anchor one gauge direction.
    def test(x, y):
        s = t = 0
        for (a, b, c), z in f.items():
            for d in range(28):
                s += z * f.get((x, c, d), 0) * f.get((y, d, c), 0) * z
                t += z * sum(
                    f.get((x, b, d), 0) * f.get((y, c, e), 0) * f.get((a, d, e), 0)
                    for e in range(28)
                )
        return Q(-s, 32), Q(-t, 32)

    assert test(0, 1) == (0, 0)
    casimir = [v / -2 for v in test(0, 0)]
    assert casimir == [-36, 18]
    # With two disks the last two trivalent tensors are metrics.
    assert sum(z * z for z in f.values()) * Q(-1, 8) == -168
    vals = []
    for shape in ((1, 1, 3), (1, 2, 2)):
        word = []
        A = []
        B = []
        i = j = 0
        for n in shape:
            A.append(2 * i + 1)
            B.append(2 * (i + n - 1))
            for e in range(i, i + n - 1):
                word.extend([10 + j, 2 * e, 2 * e + 3])
                j += 1
            i += n
        word += B + A
        assert sorted(word) == list(range(12))
        sign = (-1) ** sum(a > b for l, a in enumerate(word) for b in word[l + 1 :])
        assert sign == -1
        vals.append(word)
    total = -sum((a * b for a, b in zip(casimir, [Q(-1, 24), Q(1, 48)])), Q()) / 4
    assert total == -Q(15, 32)
    return dict(
        words=vals,
        gauge_colors=list(map(str, casimir)),
        disk_color=-168,
        gauge_factor=str(total),
    )


def collect(table):
    """Endpoint symmetrisation, simultaneously for both graph shapes."""
    # k_B=P-(k_1+k_2)/2. Reversing the endpoints negates P and the determinant.
    change = ((1, 0, 0), (0, 1, 0), (Q(-1, 2), Q(-1, 2), 1))

    def mean(t, n):
        entries = list(product(range(3), repeat=n))
        return {
            idx: sum(
                Q(v) * prod(change[i][j] for i, j in zip(ids, idx))
                for ids, v in zip(entries, t, strict=True)
            )
            for idx in entries
            if idx.count(2) % 2
        }

    gauge = [mean(table[g][0], 1) for g in table]
    assert gauge == [{(2,): Q(-1, 24)}, {(2,): Q(1, 48)}]
    lhs, rhs = [mean(table[g][3], 3) for g in table]
    result = {i: 42 * (lhs[i] + rhs[i]) for i in lhs if lhs[i] + rhs[i]}
    assert result == {
        idx: Q(7 * v, 4320)
        for idx, v in {
            (0, 1, 2): 16,
            (0, 2, 1): -8,
            (1, 2, 0): 16,
            (1, 0, 2): -8,
            (2, 1, 0): 124,
            (2, 0, 1): -29,
        }.items()
    }
    # Unit frame at (1,1,1,0)/sqrt(3), checking the signed residuals in units sqrt(2).
    from sympy import sqrt, symbols

    A = Matrix([[1, 1, 1, 0], [1, 1, -2, 0], [1, -1, 0, 0], [0, 0, 0, -1]])
    E = diag(1 / sqrt(3), 1 / sqrt(6), 1 / sqrt(2), 1) * A
    assert E.det() == 1 and E * E.T == Matrix.eye(4)
    z = symbols("z:3")
    S = E.T * Matrix((1, *z))
    W = S[0] * S[1]
    subs = dict.fromkeys(z, 0)
    k = (0, 0, 1)
    D = det(
        k,
        tuple(W.diff(i).subs(subs) for i in z),
        tuple(W.diff(i, z[1]).subs(subs) for i in z),
    )
    assert D == -sqrt(2) / 3
    assert -Q(15, 32) * (-D) / sqrt(2) == -Q(5, 32)
    assert (-result[2, 1, 0] - result[2, 0, 1]) * (-D) / sqrt(2) == -Q(133, 2592)
    return dict(
        disk={"".join(map(str, i)): str(v) for i, v in result.items()},
        gauge_test="-5/32",
        disk_test="-133/2592",
    )


def run():
    samples = []
    for k, U, c in [
        ([(1, 2, 4), (2, -2, 1), (3, 0, 2)], [(4, -1, 2), (-3, 0, 1)], 0),
        ([(1, 0, 0), (0, 1, 0), (0, 0, 1)], [(1, 2, 1), (0, 2, -1)], 2),
    ]:
        rows = []
        for shape in ((1, 1, 3), (1, 2, 2)):
            X = [fmpq(i, 10) for i in [2, 3, 5]]
            Y = []
            times = []
            L = fmpq(1)
            for i, n in enumerate(shape):
                z = [fmpq(l, n * (n + 1) // 2) for l in range(1, n + 1)]
                Y += z
                times.extend(t / X[i] for t in z)
                L *= prod(z) * (2 / X[i]) ** (n - 1)
            polys = projective(shape, k, U, c)
            shifted = raw(shape, k, U, c, [asfrac(t) for t in times])
            trial = [asfrac(p(*X, *[1 / x for x in X], *Y, 0, 0, 0) * L) for p in polys]
            assert shifted == trial
            moments = [integrate(shape, p) for p in polys]
            if shape == (1, 1, 3):
                expected = Q(-det(*k) * (3 * k[2][c] + k[0][c] + 2 * k[1][c]), 72)
            else:
                expected = Q(det(*k) * (2 * k[2][c] + k[0][c] + k[1][c]), 96)
            assert moments[0] == expected, (moments, expected)
            rows.append(
                dict(
                    shape=shape,
                    times=list(map(str, times)),
                    pointwise=list(map(str, shifted)),
                    integrated=list(map(str, moments)),
                )
            )
        samples.append(dict(k=k, U=U, exterior_index=c, graphs=rows))
    table = tensor()
    return dict(tensor=table, colour=color(), aggregate=collect(table), checks=samples)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
