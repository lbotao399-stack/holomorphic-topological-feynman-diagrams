"""Exact first rotation transition on simple passive poles with three jets."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

import flint
from flint import fmpq as Q
from flint import fmpq_poly as Poly
from flint import fmpz_mat as Mat
from flint import fmpz_poly as Int

src = run_path(str(Path(__file__).with_name("singular-transition.py")))


@cache
def gamma_cols(n):
    # Entries are (y exponent, normalized cubic parameters a,b). In the
    # gamma coefficient the binary degree drops by three.

    def block(p, r, q=None, l=None):
        F = {} if q is not None else src["mul"]({(p, 0, 0, 0): 1}, *[src["Z"]] * r)
        W = [{}, {}]
        prev = {}
        steps = p + r if q is None else q + 1
        for s in range(steps - 1, -1, -1):
            A = [defaultdict(int), defaultdict(int)]
            for (h, i, j, k), v in F.items():
                if h == s + 1:
                    A[0][i, j, k] += v * h
            # prev is W_{s+1} from the unperturbed problem.
            for u, v in prev.items():
                A[1][u] += (s + 1) * v
            if q is not None:
                c = Q(
                    factorial(q) * factorial(l), factorial(l + s + 1) * factorial(q - s)
                )
                W[0] = {
                    (i + l + s + 1, j, k): c * v
                    for (i, j, k), v in src["H"](q - s).items()
                }
            for e in range(2):
                for (i, j, k), v in W[e].items():
                    t = n - 2 * s - 1 - i - 3 * e
                    assert t >= 0
                    A[e][i + 2, j + 1, k] += 3 * t * v
                    A[e][i + 1, j, k + 1] += (2 * t - i) * v
                    if i:
                        A[e][i - 1, j, k] -= 3 * i * v
            prev = W[0]
            if s:
                W = [
                    {
                        u: -Q(v) / (n - 2 * s - u[0] + 1 - 3 * e)
                        for u, v in L.items()
                        if v
                    }
                    for e, L in enumerate(A)
                ]
        return [src["add"](x) for x in A]

    C = [
        block((n + 2 - 3 * v) // 2, v)
        for v in [*range(1, (n + 2) // 3 + 1), 0]
        if (n - v) % 2 == 0
    ]
    C.extend(block(0, 0, q, n - 2 - 3 * q) for q in range((n - 2) // 3 + 1))
    V = src["cols"](n)
    assert len(C) == len(V)
    for (L, G), (d, cols) in zip(C, V):
        assert L == cols[0]
        assert all(i - d - 2 == 3 * a + 2 * b for i, a, b in G)
    return [x[1] for x in C]


def gamma_row(n, v, x):
    # Solve with a power of b inverted, hence only I on the overlap.

    y = defaultdict(int)
    for l, col in enumerate(gamma_cols(n + 3)):
        for (i, p, q), w in col.items():
            for (k, a, b), z in x.items():
                if i == k:
                    y[l, p + a, q + b] += w * z
    return src["localized"](n + 3, v - 2, src["add"](y), 0, 1)


C = Poly([0, 1])
J = 3 * C - C**3
D = (C**2 - 1) / 3


def scalar(n, x):
    # The common normalized choice I=1 keeps every J-power separately.

    def val(h):
        return (
            sum(
                (
                    Q(v)
                    * comb(n - h, i - h)
                    * Q(-1, 3) ** (i - h + k)
                    * Q(1, 27) ** j
                    * J**j
                    * C ** (i - h)
                    for (i, j, k), v in x.items()
                    if i >= h
                ),
                Poly([]),
            )
            * D**h
        )

    return [val(h) for h in range((n + 1) // 2)]


@cache
def gen(n):
    # Clear the same denominators on both rows of a lifted generator.

    V = []
    for v, x in src["KG"](n):
        y = gamma_row(n, v, x) if n <= 20 else {}
        U = scalar(n, x)
        T = scalar(n + 3, y)
        f = lcm(*(int(t.denom()) for t in U + T))
        g = gcd(*(int(e) for p in U + T for e in (p * f).numer()))

        def clear(u, f=f, g=g):
            z = u * Q(f, g)
            assert z.denom() == 1
            return z.numer()

        V.append(([clear(u) for u in U], [clear(u) for u in T]))
    return V


@cache
def words(g):
    return [
        h
        for h in product(*(range((n + 1) // 2) for n in g))
        if all(g[i] < g[i + 1] or h[i] <= h[i + 1] for i in range(len(g) - 1))
    ]


@cache
def base(g, N):
    return [
        (h, i, j)
        for h in words(g)
        for j in range((N - 3 - sum(h)) // 2 + 1)
        if (i := N - 3 - sum(h) - 2 * j) >= 0
    ]


X = Int([0, 1])


@cache
def tr(i):
    # Coefficient of c^2 in the reduced power, as a polynomial in J.
    return Int([int(i == 2)]) if i < 3 else 3 * tr(i - 2) - X * tr(i - 3)


@cache
def factors(i, j):
    return X**i * (X**2 - 1) ** j * (X**2 - 4) ** 7


@cache
def trmat(parity):
    rows = [list(tr(i))[parity::2] for i in range(parity, 90, 2)]
    return Mat([x + [0] * (15 - len(x)) for x in rows])


def block(g, u, w=None):
    # w is the single jet undergoing the rotation derivative. The same
    # factorial scaling and power of three are suppressed on target columns.

    t = tuple(sorted(n + 3 * (i == w) for i, n in enumerate(g)))
    h = 23 - 2 * (1 + 1 + u - int(w is not None))
    adj = [
        p
        for p in permutations(range(3))
        if tuple(t[i] for i in p) == tuple(n + 3 * (j == w) for j, n in enumerate(g))
    ]
    B = base(t, h)
    vs = []
    for row in words(g):
        parity = (sum(src["KG"](n)[i][0] for n, i in zip(g, row)) + h - 3) % 2
        F = [gen(n)[r][int(i == w)] for i, (n, r) in enumerate(zip(g, row))]
        J = []
        tmp = {}
        for idx, i, j in B:
            if idx not in tmp:
                tmp[idx] = sum(
                    (F[0][idx[a]] * F[1][idx[b]] * F[2][idx[c]] for a, b, c in adj),
                    Int([]),
                )
            T = tmp[idx] * factors(i, j)
            L = list(T)
            assert len(L) <= 90 and not any(L[1 - parity :: 2])
            L = L[parity::2]
            J.append(L + [0] * (45 - len(L)))
        vs.extend((Mat(J) * trmat(parity)).transpose().tolist())
    return t, Mat(vs)


def slim(M):
    W = []
    for row in M.tolist():
        f = gcd(*(int(v) for v in row))
        if f:
            W.append([v // f for v in row])
    return Mat(W)


def modpiv(M):
    V = flint.nmod_mat(M, 1000003)
    q, r = V.rref()
    return [next(j for j in range(q.ncols()) if q[i, j]) for i in range(r)]


def select_cols(M, ix):
    A = M.tolist()
    return Mat([[r[i] for i in ix] for r in A])


def select_rows(M, ix):
    A = M.tolist()
    return Mat([A[i] for i in ix])


@cache
def targetker(t):
    # Only need the right kernel of a subset of the ordinary target rows.

    _, B = block(t, 2)
    ix = modpiv(B.transpose())
    selected = slim(select_rows(B, ix))
    Q, k = selected.nullspace()
    assert len(ix) + k == B.ncols()
    K = slim(Q.transpose()).transpose()
    assert K.ncols() == k and (selected * K).is_zero()
    return K


def test(g):
    # Every equation is checked on every row over the integers.
    _, S = block(g, 3)
    U = select_cols(S, modpiv(S))
    ri = modpiv(U.transpose())
    assert len(ri) == U.ncols()
    U0 = select_rows(U, ri)
    out = []
    for w in (q for q in range(3) if q == 0 or g[q - 1] != g[q]):
        t, T = block(g, 3, w)
        for q in range(w + 1, 3):
            if g[q] == g[w]:
                T += block(g, 3, q)[1]
        K = targetker(t)
        M = T * K
        del T
        R, d = U0.solve(select_rows(M, ri)).numer_denom()
        assert U * R == M * d, (g, w, t)
        out.append(K.ncols())
    print(*g, S.ncols(), len(ri), *out, flush=True)
    return len(out)


def main():
    checks = 0
    print(
        "jets | source columns | selected source rank | target nullities in degree order"
    )
    for g in combinations_with_replacement(range(4, 21), 3):
        if sum(g) == 28:
            checks += test(g)
    print("checked rotation blocks", checks)
    print("target profiles", targetker.cache_info().currsize)


if __name__ == "__main__":
    main()
