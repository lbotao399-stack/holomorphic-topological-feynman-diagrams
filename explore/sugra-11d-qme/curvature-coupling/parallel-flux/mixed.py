"""Exact scalar Kaluza-Klein bound for magnetic AdS3 times four unit spheres.

Matrix entries use F/sqrt(3) and zeta/sqrt(3), so all coefficients are rational
at a Pythagorean flux. No numerical eigenvalue estimates enter the bound.
"""

import itertools
from collections import Counter
from math import gcd, prod
from typing import NamedTuple

import sympy as s
from flint import fmpq as Q
from flint import fmpq_poly as Poly
from flint import fmpz_mat as Mat

a, b = s.symbols("a b")


class Blocks(NamedTuple):
    wave: int
    E: s.Matrix
    R: s.Matrix
    HH: s.Matrix
    HA: s.Matrix
    AH: s.Matrix
    AA: s.Matrix
    Z: s.Matrix
    Zt: s.Matrix
    BB: s.Matrix


def sign(seq):
    return (-1) ** sum(i > j for i, j in itertools.combinations(seq, 2))


def matrices(ls, f, check=False):
    """Return the mass operator, constraints and blocks for the shifted determinant."""
    lam = [i * (i + 1) for i in ls]
    n = sum(lam)

    # The four ordered letters are Y, dY, *dY, Y times the area form.
    # Bits mark the occupied local direction(s) for exterior products.
    def letters(i):
        return (0, 1, 2, 3) if ls[i] else (0, 3)

    def indices(w):
        return tuple(
            2 * i + j for i, t in enumerate(w) for j in range(2) if t & (1 << j)
        )

    omega = {k: [] for k in range(9)}
    for w in itertools.product(*(letters(i) for i in range(4))):
        omega[len(indices(w))].append(w)

    # The same labels have squared norms 1, lambda_i, lambda_i, 1.
    def weight(w):
        return prod(lam[i] for i, t in enumerate(w) if t in (1, 2))

    g = [s.diag(*[weight(w) for w in omega[k]]) for k in range(9)]

    def d(k):
        mat = s.zeros(len(omega[k + 1]), len(omega[k]))
        for j, w in enumerate(omega[k]):
            for i, t in enumerate(w):
                if not ls[i] or t in (1, 3):
                    continue
                v = w[:i] + (t + 1,) + w[i + 1 :]
                mat[omega[k + 1].index(v), j] = (-1) ** len(indices(w[:i])) * (
                    1 if t == 0 else -lam[i]
                )
        return mat

    ds = [d(k) for k in range(8)]
    dc = [g[k].inv() * ds[k].T * g[k + 1] for k in range(8)]
    for k in range(1, 8):
        assert ds[k - 1] * dc[k - 1] + dc[k] * ds[k] == n * s.eye(len(omega[k]))
    pairs = list(itertools.combinations(range(4), 2))
    source = {(2 * i, 2 * i + 1, 2 * j, 2 * j + 1): a for (i, j), a in zip(pairs, f)}
    basis = [[indices(w) for w in omega[k]] for k in range(9)]
    F = s.Matrix([source.get(key, 0) for key in basis[4]])
    N1 = len(omega[1])
    N3 = len(omega[3])
    # insert maps a one-form to contraction into F. Z is star(F wedge -).
    Z = s.zeros(N3, N1)
    insert = s.zeros(N3, N1)
    for j, (a,) in enumerate(basis[1]):
        for word, c in source.items():
            if a in word:
                v = tuple(i for i in word if i != a)
                insert[basis[3].index(v), j] = (-1) ** word.index(a) * c
            else:
                v = tuple(i for i in range(8) if i != a and i not in word)
                Z[basis[3].index(v), j] = sign(word + (a,) + v) * c
    J = g[1].inv() * insert.T * g[3]
    Zt = g[1].inv() * Z.T * g[3]
    # Sphere metrics, trace-free symmetrized gradients, and cross terms.
    raw = [("g", j) for j in range(4)]
    raw += [("d", i, k) for i in range(4) if ls[i] > 1 for k in range(2)]
    raw += [
        ("m", a, b)
        for (a,), (b,) in itertools.combinations(basis[1], 2)
        if a // 2 != b // 2
    ]
    N = len(raw)
    weights = []
    div = s.zeros(N1, N)
    W = s.zeros(len(basis[4]), N)
    T = s.zeros(1, N)

    def col(a):
        return basis[1].index((a,))

    # Build divergence and the slot action W(H)=H.F at the same time.
    for j, mode in enumerate(raw):
        typ, i, *r = mode
        if typ == "g":
            weights.append(2)
            T[j] = 2
            if lam[i]:
                div[col(2 * i), j] = 1
            acts = [(2 * i, 2 * i), (2 * i + 1, 2 * i + 1)]
        elif typ == "d":
            weights.append(lam[i] * (lam[i] - 2) // 2)
            div[col(2 * i + r[0]), j] = -(lam[i] - 2) // 2
            acts = []
        else:
            (other,) = r
            weights.append(2 * lam[i // 2] * lam[other // 2])
            if i % 2 == 0:
                div[col(other), j] = -lam[i // 2]
            if other % 2 == 0:
                div[col(i), j] = -lam[other // 2]
            acts = [(i, other), (other, i)]
        for a, b in acts:
            for key, c in source.items():
                if a in key and (a == b or b not in key):
                    new = tuple(b if v == a else v for v in key)
                    W[basis[4].index(tuple(sorted(new))), j] += sign(new) * c
    hg = s.diag(*weights)
    gg = hg.inv() * T.T
    Wt = hg.inv() * W.T * g[4]
    Dt = hg.inv() * div.T * g[1]
    t = F.T * g[4] * ds[3]
    if check:
        assert J * Z == s.zeros(N1)
        assert J * insert == 2 * s.eye(N1)
        assert Zt * Z == 2 * s.eye(N1)
        assert t == -dc[0] * J
    # Blocks on H, zeta and beta. Factor three from two F insertions.
    HH = (n - 2) * s.eye(N) + 3 * Wt * W - 2 * gg * T
    HA = -6 * Dt * J - 6 * Wt * ds[3] + 2 * gg * t
    HB = -6 * Wt * ds[3] * Z
    AH = -dc[3] * (W + F * T)
    AA = dc[3] * ds[3]
    AB = AA * Z
    BH = s.zeros(N1, N)
    BA = 3 * Zt
    BB = dc[1] * ds[1] + 6 * s.eye(N1)
    E = s.Matrix.vstack(
        *(s.Matrix.hstack(*row) for row in ((HH, HA, HB), (AH, AA, AB), (BH, BA, BB)))
    )
    R = s.Matrix.vstack(
        (div + ds[0] * T).row_join(-3 * J).row_join(s.zeros(N1, N1)),
        s.zeros(len(omega[2]), N).row_join(dc[2]).row_join(s.zeros(len(omega[2]), N1)),
    )

    if check:
        # The two constraints propagate by lambda-2 and zero respectively.
        assert R * E == s.diag((n - 2) * s.eye(N1), s.zeros(R.rows - N1)) * R
        # Orthogonal projections onto co-closed forms in positive degree.
        P = AA / n
        U = dc[1] * ds[1] / n
        kinetic = n * s.eye(N1) + 3 * U * Zt * (s.eye(N3) - P) * Z * U
        A = s.zeros(N3, N).row_join(P).row_join(P * Z)
        G = (
            s.diag((hg + T.T * T) / 2, s.zeros(N3), g[1] * U * kinetic * U)
            + 3 * A.T * g[3] * A
        )
        V = s.Matrix.hstack(*R.nullspace())
        assert (V.T * G * E * V).is_symmetric()
        gauge = s.zeros(N, 1).col_join(-Z * ds[0]).col_join(ds[0])
        assert E * gauge == G * gauge == s.zeros(E.rows, 1)
        assert (V.T * G * V).to_DM().rank() == V.cols - 1
        assert R * gauge == s.zeros(R.rows, 1)
    return Blocks(n, E, R, HH, HA, AH, AA, Z, Zt, BB)


def interpolate(points):
    p = Poly([0])
    base = Poly([1])
    for x, y in points:
        p += base * ((y - p(x)) / base(x))
        base *= Poly([-x, 1])
    return p


triples = sorted(
    (i * i + j * j, i * i - j * j, 2 * i * j)
    for i in range(2, 30)
    for j in range(1, i)
    if gcd(i, j) == 1
)
triples.insert(0, (1, 0, 1))


def integer(mat):
    return Mat(mat.rows, mat.cols, [int(v) for v in mat])


def prove(ls):
    """Shift by 3/4. Clear the three-form block and interpolate the determinant."""
    q = s.Rational(3, 4)
    u, v = int(q.p), int(q.q)
    n, E, _, HH, HA, AH, AA, Z, Zt, BB = matrices(ls, [a, b, 1, -1, b, a])
    N, N1, N3 = HH.rows, BB.rows, AA.rows
    # (q + delta d)^{-1} = L/[q(n+q)] on internal three-forms.
    L = (n + q) * s.eye(N3) - AA
    C = v**3 * (
        s.diag(
            (HH + q * s.eye(N)) * q * (n + q), (BB + (q - 6) * s.eye(N1)) * q * (n + q)
        )
        - (HA.col_join(3 * Zt)) * L * AH.row_join(-q * Z)
    )
    D = C.rows
    assert D == N + N1
    monoms = [1, a, b, a * a, a * b, b * b]
    vdict = {}
    for c in set(C):
        t = c.expand()
        row = tuple(
            t.subs({a: 0, b: 0}) if m == 1 else t.coeff(m).subs({a: 0, b: 0})
            for m in monoms
        )
        assert all(v.is_Integer for v in row)
        assert t == sum(v * m for v, m in zip(row, monoms))
        vdict[c] = [int(v) for v in row]
    coefs = [Mat(D, D, [vdict[c][i] for c in C]) for i in range(6)]

    def value(p, x, y):
        z, xa, xb, xaa, xab, xbb = coefs
        return (
            z * (p * p)
            + xa * (p * x)
            + xb * (p * y)
            + xaa * (x * x)
            + xab * (x * y)
            + xbb * (y * y)
        ).det()

    points = [
        (Q(x * x, y * y), Q(value(p, x, y), y ** (2 * D)))
        for p, x, y in triples[: D + 1]
    ]
    result = interpolate(points)
    assert result.degree() == D and result[D] == value(1, 1, 0)

    assert all(y > 0 for y in result.coeffs())
    # Direct determinants at two independent points check the Schur reduction.
    rank = AA.rank()
    for p, x, y in [(1, 0, 1), (5, -3, 4)]:
        H = (v * E + u * s.eye(E.rows)).xreplace(
            {a: s.Rational(x, p), b: s.Rational(y, p)}
        )
        H *= p**2
        assert all(t.is_Integer for t in H)
        M = integer(H)
        if x == 0:
            char = (-M).charpoly()
            assert all(t > 0 for t in char.coeffs())
            assert char[0] == M.det()
        expected = (
            s.Rational(int(M.det()), (p * p * v) ** E.rows) * (v**3 * q * (n + q)) ** D
        )
        actual = (
            s.Rational(int(value(p, x, y)), p ** (2 * D))
            * q ** (N3 - rank)
            * (n + q) ** rank
        )
        assert actual == expected
    return n, E.rows, D


def leading_pair():
    """Exact characteristic polynomial at degrees (1,1,0,0)."""
    x, u = s.symbols("x u")
    data = matrices((1, 1, 0, 0), [a, b, 1, -1, b, a])
    D = data.HH.rows + data.BB.rows
    V = []
    curves = []
    for p, j, other in triples[: D + 1]:
        A, B = s.Rational(j, p), s.Rational(other, p)
        mat = data.E.xreplace({a: A, b: B})
        curves.append(mat.charpoly(x).all_coeffs())
        V.append([(A * A) ** i for i in range(D + 1)])
    coeff = s.Matrix(V).inv() * s.Matrix(curves)
    poly = (
        s.Matrix([[u**i for i in range(D + 1)]])
        * coeff
        * s.Matrix([x**i for i in range(data.E.rows, -1, -1)])
    )[0]
    q = x**2 + (3 * u - 20) * x + 88 - 24 * u
    r = (
        x**4
        - (9 * u + 28) * x**3
        + (-36 * u**2 + 216 * u + 252) * x**2
        + (360 * u**2 - 1332 * u - 784) * x
        + 864 * u**2
        + 720 * u
        + 640
    )
    A = 36 * x**3 - 792 * x**2 + 3744 * x - 6912
    B = 15 * x**4 - 528 * x**3 + 5436 * x**2 - 14160 * x - 11904
    C = x**5 - 52 * x**4 + 940 * x**3 - 6736 * x**2 + 13504 * x + 17408
    P = A * u**2 + B * u + C
    assert not s.expand(poly - x**6 * (x - 2) ** 4 * (x - 8) * q**2 * r * P)
    print("degrees 1,1,0,0: characteristic polynomial factored, degree", data.E.rows)
    print("quintic coefficients by descending x degree", s.Poly(P, x).all_coeffs())
    y = s.Symbol("y")
    for f in (q, r, P.diff(x)):
        for c in s.Poly(f.subs(x, -y), y).all_coeffs():
            test = s.Poly(s.cancel(c.subs(u, y / (1 + y)) * (1 + y) ** 2), y)
            assert min(test.all_coeffs()) > 0
    assert P.subs(x, 0).expand() == (-128 * (3 * u + 8) * (18 * u - 17)).expand()
    hi = -s.Rational(3, 4)
    lo = -s.Rational(9, 10)
    mid = -s.Rational(8, 9)
    assert [P.subs({x: hi, u: t}) for t in (0, s.Rational(1, 2))] == [
        s.Rational(3151613, 1024),
        s.Rational(1569995, 1024),
    ]
    disc = (B**2 - 4 * A * C).expand()
    assert disc.subs(x, lo) < 0 and P.subs({x: mid, u: s.Rational(1, 4)}) > 0
    # B(-y)+2u A(-y) increases with y for all relevant u.
    for z in (s.Rational(1, 5), s.Rational(1, 3), s.Rational(1, 2)):
        dz = (B + 2 * z * A).subs(x, -y)
        assert min(s.Poly(dz.diff(y), y).all_coeffs()) > 0
        if z == s.Rational(1, 5):
            assert dz.subs(y, -mid) > 0
        else:
            assert dz.subs(y, -lo) < 0
    primitive = s.Poly(disc, x).primitive()[1]
    assert s.Poly(primitive, x, modulus=7).is_irreducible
    print("primitive discriminant, irreducible modulo 7", primitive.all_coeffs())
    print("sharp infimum lies in", lo, mid)


def orbit(ls):
    first, second = sorted((sorted((ls[0], ls[3])), sorted((ls[1], ls[2]))))
    return first[0], second[0], second[1], first[1]


def main():
    f = [s.Rational(3, 5), s.Rational(4, 5), 1, -1, s.Rational(4, 5), s.Rational(3, 5)]
    for degrees in ((1, 0, 0, 0), (1, 1, 0, 0), (1, 2, 1, 0), (1, 2, 3, 4)):
        matrices(degrees, f, check=True)
    print(
        "constraints, null direction and symmetric physical pairing checked on 4 sectors"
    )
    leading_pair()
    cases = Counter(
        orbit(ls)
        for ls in itertools.product(range(7), repeat=4)
        if sum(i * (i + 1) for i in ls) < 50 and sum(i > 0 for i in ls) > 1
    )
    assert sum(cases.values()) == 743 and len(cases) == 131
    assert cases.pop(orbit((1, 1, 0, 0))) == 4
    results = Counter()
    for ls in sorted(cases):
        n, dim, degree = prove(ls)
        results[n, dim, degree] += 1
    print("lambda, ordered tuples, representatives, max full dimension, max degree")
    for n in sorted({j[0] for j in results}):
        part = [(dim, d) for j, dim, d in results if j == n]
        print(
            n,
            sum(
                count
                for ls, count in cases.items()
                if sum(i * (i + 1) for i in ls) == n
            ),
            sum(results[n, dim, d] for dim, d in part),
            max(k[0] for k in part),
            max(k[1] for k in part),
        )
    print(
        "positive coefficients: characteristic, determinant",
        sum(count * (dim + 1) for (_, dim, _), count in results.items()),
        sum(count * (degree + 1) for (_, _, degree), count in results.items()),
    )


if __name__ == "__main__":
    main()
