"""A simultaneous support and translation test for restricted mixed inputs."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpq_mat, fmpq_poly, nmod_mat, nmod_poly

D = Path(__file__).resolve().parent
M = run_path(str(D / "mixed-rotation-joint.py"))
R = M["rot"]
B = M["binary"]
p = 1000003


def mod(x):
    x = Q(x)
    return int(x.numer()) * pow(int(x.denom()), -1, p) % p


def mat(rows):
    return nmod_mat(rows, p)


def poly(x):
    return nmod_poly(x, p)


def rows(A, I):
    return mat([[A[i, j] for j in range(A.ncols())] for i in I])


def cols(A, J):
    return rows(A.transpose(), J).transpose()


def piv(A):
    T, k = A.rref()
    return [next(j for j in range(T.ncols()) if T[i, j]) for i in range(k)]


X = poly([0, 1])
d = (X**2 - 1) * pow(3, -1, p)
delta = (X**2 - 4) * pow(3, -1, p)


def variation(n, k, e):
    v, x = B["KG"](n)[k]
    if e == 0:
        return x
    if e == 1:
        return B["localized"](n + 1, v - 2, B["comp"](n + 1, 2, x), 0, 1)
    return M["lift"](n, v, x)[int(e == 2), int(e == 3)]


@cache
def fields(n, k, e):
    # The first list gives support polynomials at a=0, b=1. The second
    # gives all y powers on d=1, c=0 before taking positive gauge pairs.
    # In both lists I=1 and J is recovered one coefficient at a time.
    x = variation(n, k, e)
    h = n + e
    F = []
    for j in range(h + 1):
        z = (
            sum(
                (
                    mod(z)
                    * comb(h - j, i - j)
                    * mod(Q(-1, 3) ** (i - j + b))
                    * mod(Q(1, 27) ** a)
                    * (3 * X - X**3) ** a
                    * X ** (i - j)
                    for (i, a, b), z in x.items()
                    if i >= j
                ),
                poly([]),
            )
            * d**j
        )
        F.append(z)
    if e == 1:
        A = fields(n, k, 0)[0]
        F = [
            (
                (X * j * A[j - 1] if j else poly([]))
                - ((h - j) * A[j] if j < h else poly([]))
                - d * z
            )
            * pow(2, -1, p)
            for j, z in enumerate(F)
        ]
    T = [poly([]) for _ in range(h + 1)]
    for (i, a, b), v in x.items():
        f = Q(-1, 2) if e == 1 else Q(1)
        T[i] += mod(v * f * Q(-1, 3) ** b * Q(1, 27) ** a) * X**a
    return F, T


def shape(e):
    # e=0,1,2,3 gives the ordinary, Hessian, f and gamma sources
    return [(1, 1, 3), (1, 2, 3), (2, 1, 3), (1, 1, 4)][e]


def pq(e):
    return (1, 8) if e == 1 else (1, 7) if e == 2 else (0, 7)


@cache
def trace(e, diagonal, t, par, m):
    a, q = pq(e)
    if e == 2 and not diagonal:
        a = 0
    P = []
    for j in range(m // 2 + 1):
        F = X ** (m - 2 * j) * d ** (j + a) * delta**q
        for b in range(t, 60, 2):
            L = [0] * b + [int(v) for v in F.coeffs()]
            assert len(L) <= 90
            L = L[par::2]
            P.append(L + [0] * (45 - len(L)))
    T = (mat(P) * nmod_mat(R["trmat"](par), p)).tolist()
    return mat(
        [
            [T[j * 30 + i][k] for j in range(m // 2 + 1) for k in range(15)]
            for i in range(30)
        ]
    )


def adj(g, t, e):
    return [
        a
        for a in permutations(range(3))
        if all(t[a[i]] - g[i] in (0, e) for i in range(3))
    ]


def support(g, t, e):
    # The sole off-diagonal target has simple passive poles at u=3.
    # For e=1 include the displacement of the jet as well as the lift.
    diag = g == t
    N = 11 if diag and e else 13
    perm = adj(g, t, e)
    assert perm
    width = len(R["base"](t, N))
    out = []
    for w in R["words"](g):
        par = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        F = [
            [fields(n, i, v - n)[0] if v - n in (0, e) else None for v in t]
            for n, i in zip(g, w)
        ]
        Z = [None] * width
        for H, idx in M["order"](t, N):
            tpar = (par + H) % 2
            L = []
            m = N - 3 - H
            for I, _ in idx:
                f = sum(
                    (F[0][a][I[a]] * F[1][b][I[b]] * F[2][c][I[c]] for a, b, c in perm),
                    poly([]),
                )
                l = f.coeffs()
                assert len(l) <= 60 and not any(l[1 - tpar :: 2])
                l = l[tpar::2]
                L.append(l + [0] * (30 - len(l)))
            T = (mat(L) * trace(e, diag, tpar, par, m)).tolist()
            for row, (_, j) in zip(T, idx):
                for k in range(m // 2 + 1):
                    Z[j + k] = row[15 * k : 15 * k + 15]
        out.extend(mat(Z).transpose().tolist())
    return mat(out)


keys = [
    (a, b, c, i)
    for a, b, c in combinations_with_replacement(range(9), 3)
    if a + b + c == 8
    for i in range(21 - sum(max(0, 4 - j) for j in (a, b, c)))
]
index = {k: i for i, k in enumerate(keys)}


@cache
def project(h):
    # Replace Y_(n,i) by the i-th coefficient in the derivative sequence
    # beginning in degree at least four at fixed t power. Symmetrize the
    # slots with equal t powers and put q_3=-q_1-q_2.
    V = defaultdict(int)
    for per in permutations(h):
        modes = tuple(n - i for n, i in per)
        if modes != tuple(sorted(modes)):
            continue
        x, _y, z = [i - max(0, 4 - l) for (n, i), l in zip(per, modes)]
        coeff = pow(prod(factorial(i) for n, i in per), -1, p) * (-1) ** z
        for j in range(z + 1):
            V[index[*modes, x + j]] += coeff * comb(z, j)
    return {k: v % p for k, v in V.items() if v % p}


def raw(g, e):
    # Coefficient of I^-1 J^-1 after projection to f^-1 alpha^-1 beta^-1.
    # Every contributing triple has sum of y exponents equal to twenty.
    out = []
    q = pq(e)[1]
    for w in R["words"](g):
        V = [[0] * len(keys) for i in range(15)]
        par = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        for z in range(3) if e else [None]:
            t = tuple(n + e * (j == z) for j, n in enumerate(g))
            assert sum(t) == 28
            F = [fields(n, i, e * (j == z))[1] for j, (n, i) in enumerate(zip(g, w))]
            for a in range(t[0] + 1):
                if not F[0][a]:
                    continue
                for b in range(t[1] + 1):
                    c = 20 - a - b
                    if c < 0 or c > t[2] or not F[1][b] or not F[2][c]:
                        continue
                    x = F[0][a] * F[1][b] * F[2][c] * (X**2 - 4) ** q * pow(27, -q, p)
                    h = tuple(sorted(zip(t, (a, b, c))))
                    cols = project(h)
                    l = x.coeffs()
                    assert not any(l[1 - par :: 2])
                    for k, v in enumerate(l[par::2]):
                        if k < 15 and v:
                            for i, r in cols.items():
                                V[k][i] += int(v) * r
        out.extend(V)
    return mat([[i % p for i in v] for v in out])


def source(g, e):
    # The free words, retained Taylor orders, and the image of the regular
    # words at d=0 give a bound on the ordinary overlap dimension.
    r, s, u = shape(e)
    m = r + 3 * s + 2 * u - 9
    l = 14 + s - r
    h = 0
    sections = []
    jets = []
    for idx in R["words"](g):
        v = sum(B["KG"](n)[i][0] for i, n in zip(idx, g))
        h += len(B["terms"](v - m - l - 5))
        for j, _ in B["terms"](m + l - v):
            sections.append((idx, j))
        t = tuple(M["src"]["retained"](n)[i] for n, i in zip(g, idx))
        q = max(0, (l + 1 - sum(t)) // 2)
        if q:
            jets.append((t, q))
    if sections:
        J = fmpq_poly([2, 1])
        A = []
        for idx, j in sections:
            row = []
            for t, q in jets:
                F = fmpq_poly([])
                for perm in adj(g, g, 0):
                    P = J**j
                    for i, n in enumerate(g):
                        P *= M["src"]["tests"](n)[idx[i], t[perm[i]]]
                    F += P
                row.extend(F[z] for z in range(q))
            A.append(row)
        assert fmpq_mat(A).rank() == len(sections)
    return h + sum(q for _, q in jets) - len(sections)


def negative(g, e):
    # Independent Laurent coordinates select ordinary kernel rows. Only
    # lower ranks of the support and translation maps are used below.
    r, s, u = shape(e)
    m = r + 3 * s + 2 * u - 9
    l = 14 + s - r
    q = pq(e)[1]
    L = []
    words = R["words"](g)
    for z, idx in enumerate(words):
        v = sum(B["KG"](n)[i][0] for n, i in zip(g, idx))
        par = v % 2
        for b in range(1, 1 + (v - m - l - 2) // 3):
            if (v - m - l - b) % 2:
                continue
            a = (v - m - l - 3 * b) // 2
            assert a >= 1
            V = [0] * 15
            for j in range(q + 1):
                k = (b + 2 * j - 1 - par) // 2
                if k >= 15:
                    continue
                assert 2 * k + par == b + 2 * j - 1
                V[k] = comb(q, j) * (-4) ** (q - j)
            L.append([0] * (15 * z) + V + [0] * (15 * (len(words) - z - 1)))
    return mat(L).transpose()


def nullrows(A, I, J, Q, W):
    V = rows(A, W)
    U = -cols(V, J) * Q
    return I + W, mat(
        [x + [int(i == k) for k in range(len(W))] for i, x in enumerate(U.tolist())]
    )


def profiles(e):
    return [
        g for g in combinations_with_replacement(range(4, 21), 3) if sum(g) == 28 - e
    ]


def main():
    # First process the ordinary simple rows. Cancel those same pivot
    # columns in every incoming row, including the induced changes in the
    # raw translation coefficient. Keep every remaining support column.
    info = {}
    seed = []
    labels = []
    coordinate = []
    total = 0
    res = 0
    for e in (0, 3, 2, 1):
        for g in profiles(e):
            b = source(g, e)
            A = support(g, g, e)
            I = piv(A.transpose())
            Y = rows(A, I)
            J = piv(Y)
            Q = cols(Y, J).inv()
            d = b - len(I)
            total += b
            res += d
            print("profile", e, *g, b, len(I), d, flush=True)
            assert d >= 0
            if e == 0:
                T = raw(g, 0)
                info[g] = (Y, J, Q, rows(T, I))
            if not d:
                continue
            V = negative(g, e)
            W = piv((V - cols(A, J) * Q * rows(V, I)).transpose())
            assert len(W) == d
            ix, U = nullrows(A, I, J, Q, W)
            assert not any((U * rows(A, ix)).entries())
            if e:
                T = raw(g, e)
            if e == 1 and g == (4, 4, 19):
                # Coefficient I^-1 J^-1 on the word (0,1,4) in the
                # normalized kernel bases, with both degree-four rows.
                word = (0, 1, 4)
                assert sum(B["KG"](n)[i][0] for n, i in zip(g, word)) == 24
                j = R["words"](g).index(word)
                L = [0] * A.nrows()
                for k in range(9):
                    L[15 * j + k] = (comb(8, k) * (-4) ** (8 - k)) % p
                coordinate.extend(
                    (U * rows(mat([L]).transpose(), ix)).transpose().tolist()[0]
                )
            else:
                coordinate.extend([0] * d)
            C = U * rows(T, ix)
            H = {}
            if e:
                for t in profiles(0):
                    if not adj(g, t, e):
                        continue
                    F = U * rows(support(g, t, e), ix)
                    L, M, X, Z = info[t]
                    P = cols(F, M) * X
                    H[t] = F - P * L
                    C -= P * Z
            seed.append((C, H))
            labels.extend((e, g) for _ in range(C.nrows()))
        A = []
        S = []
        for C, H in seed:
            for i, row in enumerate(C.tolist()):
                v = []
                for t, (L, M, X, Z) in info.items():
                    if t in H:
                        v += [H[t][i, j] for j in range(L.ncols())]
                    else:
                        v += [0] * L.ncols()
                A.append(v + row)
                S.append(v)
        r = mat(A).rank()
        assert r == res - int(e == 1)
        print(
            "total",
            e,
            "bound",
            total,
            "diagonal",
            total - res,
            "remaining",
            res,
            "support",
            mat(S).rank(),
            "combined",
            r,
            "overall",
            total - res + r,
            flush=True,
        )
    assert len(keys) == 157 and (total, res) == (14262, 90)
    edge = (1, (4, 4, 19))
    J = [i for i, k in enumerate(labels) if k != edge]
    assert len(J) == 86 and rows(mat(A), J).rank() == 86
    print("independent residual rows outside", *edge[1], len(J))
    augmented = mat([v + [c] for v, c in zip(A, coordinate)])
    assert len(coordinate) == res and augmented.rank() == res
    print("with Laurent word 0 1 4", total - res + augmented.rank())


if __name__ == "__main__":
    main()
