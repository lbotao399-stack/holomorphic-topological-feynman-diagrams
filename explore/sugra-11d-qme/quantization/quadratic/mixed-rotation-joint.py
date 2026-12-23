"""Simultaneous target primitives at rotation poles two and one over Q."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpz_mat as Mat
from flint import fmpz_poly as Int
from flint import nmod_mat

D = Path(__file__).resolve().parent
five = run_path(str(D / "mixed-rotation-five.py"))
src = five["src"]
rot = five["rot"]
binary = rot["src"]


def rows(M, I):
    return Mat([[M[i, j] for j in range(M.ncols())] for i in I])


cols = rot["select_cols"]
slim = rot["slim"]
piv = rot["modpiv"]
# On the sources take gamma through order three. The passive primitives
# use beta through order two, with the same gamma lift through order one.
shifts = {2 * b + 3 * g: (b, g) for g in range(4) for b in range(3) if b == 0 or g <= 1}
assert len(shifts) == 8


@cache
def gauge(n):
    # D_n^(b,g) is the coefficient of beta^b gamma^g on the normalized
    # binary family P_3 + beta t. Check both axes independently.
    terms = [shifts[i] for i in sorted(shifts) if n - i >= 4]

    def col(p, r, q=None, l=None):
        F = [
            {}
            if q is not None or a > r
            else binary["scale"](
                binary["mul"]({(p, 0, 0, 0): 1}, *[binary["Z"]] * (r - a)), comb(r, a)
            )
            for a in range(3)
        ]
        W = {pair: {} for pair in terms}
        prev = {pair: {} for pair in terms}
        for s in range((p + r if q is None else q + 1) - 1, -1, -1):
            A = {pair: defaultdict(int) for pair in terms}
            for a, g in terms:
                if not g:
                    for (h, i, j, k), v in F[a].items():
                        if h == s + 1:
                            A[a, g][i, j, k] += v * h
                    if q is not None:
                        W[a, g] = {}
                        if s + a <= q:
                            c = Q(
                                factorial(q) * factorial(l),
                                factorial(l + s + 1)
                                * factorial(q - s - a)
                                * factorial(a),
                            )
                            W[a, g] = {
                                (i + l + s + 1, j, k): c * v
                                for (i, j, k), v in binary["H"](q - s - a).items()
                            }
                else:
                    for i, v in prev[a, g - 1].items():
                        A[a, g][i] += (s + 1) * v
                for (i, j, k), v in W[a, g].items():
                    t = n - 2 * s - 1 - i - 2 * a - 3 * g
                    assert t >= 0
                    A[a, g][i + 2, j + 1, k] += 3 * t * v
                    A[a, g][i + 1, j, k + 1] += (2 * t - i) * v
                    if i:
                        A[a, g][i - 1, j, k] -= 3 * i * v
                        if (a + 1, g) in A:
                            A[a + 1, g][i - 1, j, k] -= i * v
            prev = W
            if s:
                W = {
                    (a, g): {
                        u: -Q(v) / (n - 2 * s - u[0] + 1 - 2 * a - 3 * g)
                        for u, v in L.items()
                        if v
                    }
                    for (a, g), L in A.items()
                }
        return {k: binary["add"](v) for k, v in A.items()}

    C = [
        col((n + 2 - 3 * v) // 2, v)
        for v in [*range(1, (n + 2) // 3 + 1), 0]
        if (n - v) % 2 == 0
    ]
    C.extend(col(0, 0, q, n - 2 - 3 * q) for q in range((n - 2) // 3 + 1))
    assert len(C) == len(binary["cols"](n))
    for L, (d, _), B, G in zip(
        C, binary["cols"](n), five["betacols"](n), src["gamma_cols"](n)
    ):
        for (a, g), v in L.items():
            assert all(i - d - 2 * g == 3 * j + 2 * k for i, j, k in v)
            if not a:
                assert v == G[g]
            if not g:
                assert v == B[a]
    return C


def lift(n, v, x):
    R = {(0, 0): x}
    for h in sorted(shifts):
        if h == 0 or n + h > 26:
            continue
        a, g = shifts[h]
        y = defaultdict(int)
        for l, col in enumerate(gauge(n + h)):
            for (b, f), z in R.items():
                if a < b or g < f:
                    continue
                for (i, p, q), w in col[a - b, g - f].items():
                    for (k, r, s), t in z.items():
                        if i == k:
                            y[l, p + r, q + s] += w * t
        R[a, g] = binary["localized"](n + h, v - 2 * g, binary["add"](y), 0, 1)
    return R


@cache
def gen(n):
    V = []
    for v, x in binary["KG"](n):
        T = {
            2 * b + 3 * g: rot["scalar"](n + 2 * b + 3 * g, y)
            for (b, g), y in lift(n, v, x).items()
        }
        f = lcm(*(int(t.denom()) for A in T.values() for t in A))
        g = gcd(*(int(e) for A in T.values() for p in A for e in (p * f).numer()))

        def clear(u, f=f, g=g):
            z = u * Q(f, g)
            assert z.denom() == 1
            return z.numer()

        V.append({h: [clear(u) for u in A] for h, A in T.items()})
    return V


def pole(r, g):
    u, d = divmod(39 - 2 * r - sum(g), 3)
    assert not d and u >= 1
    return u


@cache
def profiles(u, r):
    return [
        (r, g)
        for g in combinations_with_replacement(range(4, 27), 3)
        if sum(g) == 39 - 2 * r - 3 * u
    ]


@cache
def assignments(s, t):
    r, g = s
    q, h = t
    if r < q or pole(r, g) < pole(q, h):
        return []
    ans = []
    for p in permutations(range(3)):
        w = [h[p[i]] - g[i] for i in range(3)]
        if all(z in shifts for z in w) and sum(shifts[z][0] for z in w) == r - q:
            ans.append(p)
    return ans


@cache
def trace(r, p, par, m):
    # Multiply a coefficient of parity p by all c^i d^j d^(r-1) Delta^7
    # with i+2j=m, then take the 15 reduced J coefficients of parity par.
    T = rot["trmat"](par)
    P = []
    for j in range(m // 2 + 1):
        F = rot["factors"](m - 2 * j, j + r - 1)
        for a in range(p, 60, 2):
            L = [0] * a + list(F)
            assert len(L) <= 90
            L = L[par::2]
            P.append(L + [0] * (45 - len(L)))
    M = (Mat(P) * T).tolist()
    return Mat(
        [
            [M[j * 30 + i][k] for j in range(m // 2 + 1) for k in range(15)]
            for i in range(30)
        ]
    )


@cache
def order(t, N):
    idx = {}
    for k, (h, _, j) in enumerate(rot["base"](t, N)):
        if not j:
            idx.setdefault(sum(h), []).append((h, k))
    return tuple(idx.items())


def block(s, t, pick=None, U=None):
    # With U supplied, form the row combination directly, including all
    # its contributions to t. Otherwise return the ordinary matrix.
    _r, g = s
    q, m = t
    h = 21 - 2 * (q + pole(q, m))
    adj = assignments(s, t)
    B = rot["base"](m, h)
    b = order(m, h)
    assert adj
    vs = []
    res = Mat(U.nrows(), len(B)) if U is not None else None
    active = {}
    if U is not None:
        for i, w in enumerate(pick):
            if any(U[j, i] for j in range(U.nrows())):
                active.setdefault(w // 15, []).append((w % 15, i))
    for wi, row in enumerate(rot["words"](g)):
        if U is not None and wi not in active:
            continue
        parity = (sum(binary["KG"](n)[i][0] for n, i in zip(g, row)) + h - 3) % 2
        F = [[gen(n)[a].get(v - n) for v in m] for n, a in zip(g, row)]
        Z = [None] * len(B)
        for H, idx in b:
            p = (parity + H) % 2
            L = []
            jmax = h - 3 - H
            for I, _ in idx:
                T = sum(
                    (F[0][a][I[a]] * F[1][c][I[c]] * F[2][d][I[d]] for a, c, d in adj),
                    Int([]),
                )
                x = list(T)
                assert len(x) <= 60 and not any(x[1 - p :: 2])
                x = x[p::2]
                L.append(x + [0] * (30 - len(x)))
            M = (Mat(L) * trace(q, p, parity, jmax)).tolist()
            for z, (_, k) in zip(M, idx):
                for j in range(jmax // 2 + 1):
                    Z[k + j] = z[15 * j : 15 * j + 15]
        if U is not None:
            P = [[0] * 15 for _ in range(U.nrows())]
            for j, k in active[wi]:
                for i in range(U.nrows()):
                    P[i][j] = U[i, k]
            res += Mat(P) * Mat(Z).transpose()
        else:
            V = Mat(Z).transpose().tolist()
            if h == 17:
                assert s == t and q == 1
                for L in V:
                    d = gcd(*(int(x) for x in L))
                    if d:
                        vs.append([x // d for x in L])
            else:
                vs.extend(V)
    return Mat(vs) if U is None else res


p = 1000003


def negative(g, u):
    # The separate negative Laurent coordinates after inverting d.
    # Each column suppresses one common nonzero normalization.
    L = []
    words = rot["words"](g)
    for z, idx in enumerate(words):
        v = sum(binary["KG"](n)[i][0] for i, n in zip(idx, g))
        par = v % 2
        for b in range(1, 1 + (v - 11 - 2 * u) // 3):
            if (v - 9 - 2 * u - b) % 2:
                continue
            a = (v - 9 - 2 * u - 3 * b) // 2
            assert a >= 1
            V = [0] * 15
            for j in range(8):
                k = (b + 2 * j - 1 - par) // 2
                if k >= 15:
                    continue
                assert 2 * k + par == b + 2 * j - 1
                V[k] = comb(7, j) * (-4) ** (7 - j)
            L.append([0] * (15 * z) + V + [0] * (15 * (len(words) - z - 1)))
    return nmod_mat(L, p).transpose()


def pick(s, A):
    # Pick some ordinary relations for target corrections. No upper
    # rank on these corrections is required.
    r, g = s
    u = pole(r, g)
    I = independent(A)
    J = piv(rows(A, I))
    V = negative(g, u)
    E = nmod_mat(A, p)
    rows0 = nmod_mat([[E[i, j] for j in J] for i in I], p)
    X = nmod_mat([[V[i, j] for j in range(V.ncols())] for i in I], p)
    H = rows0.solve(X)
    B = nmod_mat([[E[i, j] for j in J] for i in range(E.nrows())], p)
    T = V - B * H
    x, r = T.transpose().rref()
    W = [next(j for j in range(x.ncols()) if x[i, j]) for i in range(r)]
    return I, W


def independent(A):
    T, k = nmod_mat(A, p).transpose().rref()
    return [next(j for j in range(T.ncols()) if T[i, j]) for i in range(k)]


s3 = [
    ((5, 5, 18), 796),
    ((5, 6, 17), 1201),
    ((5, 8, 15), 1426),
    ((5, 9, 14), 1561),
    ((5, 11, 12), 1606),
    ((6, 8, 14), 1247),
    ((6, 11, 11), 931),
    ((8, 8, 12), 887),
    ((8, 9, 11), 1786),
]

seeds = {(1, g): [i] for g, i in s3 + five["selected"]}


def minimize(M, d):
    if d == 1:
        return M, 1
    v = gcd(d, *(int(x) for x in M.entries()))
    return M / v, d // v


def add(W, h, M, z):
    if M.is_zero():
        return
    if h in W:
        A, d = W[h]
        l = lcm(d, z)
        M = M * (l // z) + A * (l // d)
        if M.is_zero():
            del W[h]
            return
        z = l
    W[h] = minimize(M, z)


def solve(A, B):
    J = piv(A)
    assert len(J) == A.nrows()
    P, d = (
        cols(A, J).transpose().solve(cols(B, J).transpose()).transpose().numer_denom()
    )
    assert d
    R = B * d - P * A
    assert cols(R, J).is_zero()
    return P, int(d), R


def one(M, i):
    return Mat([[M[i, j] for j in range(M.ncols())]])


def cancel(Jobs, s):
    # Eliminate the current profile from every remaining row. Pivots
    # can only come from free target corrections, never source rows.
    # Keep each row as a dictionary of (integer numerator, denominator).
    src = [i for i, W in Jobs.items() if s in W]
    if not src:
        return 0
    free = [i for i in src if i[0] > 0]
    assert free, ("no primitive", s, src)
    F = Mat([Jobs[i][s][0].entries() for i in free])
    I = piv(slim(F).transpose())
    A = rows(F, I)
    T = [free[i] for i in I]
    V = [i for i in src if i not in T]
    if V:
        B = Mat([Jobs[i][s][0].entries() for i in V])
        P, d, R = solve(A, B)
        assert R.is_zero(), ("no complete primitive", s, len(I), len(V))
        for j, x in enumerate(V):
            _, z = Jobs[x].pop(s)
            for k, y in enumerate(T):
                c = int(P[j, k])
                if c:
                    z0 = Jobs[y][s][1]
                    for h, (M, e) in Jobs[y].items():
                        if h != s:
                            add(Jobs[x], h, M * (-c * z0), e * z * d)
    for x in T:
        del Jobs[x]
    assert not any(s in W for W in Jobs.values())
    return len(I)


def target(s):
    r, g = s
    u = pole(r, g)
    return [
        t
        for v in range(min(u, 3), 0, -1)
        for q in range(r, 0, -1)
        for t in profiles(v, q)
        if t != s and assignments(s, t)
    ]


def step(Jobs, s, stepno, pool):
    # First use ordinary pivot rows, retaining their same-lift terms
    # on all subsequent profiles. Then use the accumulated free rows.
    r, g = s
    u = pole(r, g)
    active = [i for i, W in Jobs.items() if s in W]
    extra = seeds.get(s, [])
    if not (active or extra or s in pool):
        return
    A = block(s, s)
    if s in pool:
        I, extra = pick(s, A)
    else:
        I = independent(A)
    S = rows(A, I)
    old = [Jobs[i].pop(s) for i in active]
    inc = rows(A, extra).tolist() if extra else []
    if u >= 3 and extra:
        assert not set(I).intersection(extra)
    del A
    B = Mat([v.entries() for v, z in old] + inc)
    P, d, R = solve(S, B)
    ds = [z * d for v, z in old] + [d] * len(extra)
    if u >= 3:
        assert R.is_zero()
    U = Mat(
        [
            [-v for v in row]
            + [int(j == i + len(old)) * d for i in range(len(extra))]
            for j, row in enumerate(P.tolist())
        ]
    )
    if extra:
        assert all(one(R, j + len(old)).is_zero() for j in range(len(extra)))
        if u >= 3:
            V = negative(g, u)
            Q = nmod_mat([[V[i, j] for j in range(V.ncols())] for i in I + extra], p)
            K = nmod_mat(one(U, len(old)), p) * Q
            assert K.rank() == 1, ("zero class", s)
        for i in range(len(extra)):
            id = ((0 if u >= 3 else stepno), s, i)
            Jobs[id] = {}
            active.append(id)
    for h in target(s):
        T = block(s, h, I + extra, U)
        for i, j in enumerate(active):
            add(Jobs[j], h, one(T, i), ds[i])
    for i, j in enumerate(active):
        add(Jobs[j], s, one(R, i), ds[i])
    killed = cancel(Jobs, s)
    for j in [i for i, W in Jobs.items() if not W and i[0] > 0]:
        del Jobs[j]

    print(u, r, *g, len(I), len(old), len(extra), killed, flush=True)
    return len(old), len(extra), killed


def main():
    pool = {(2, g) for g in five["Doubles"]} | {(3, five["Triple"])}
    pool.update(t for s in tuple(pool) for t in target(s) if t[0] > 1)
    assert len(pool) == 29
    jobs = {}
    stepno = 0
    print("u r degrees | pivots incoming added eliminated")
    for u in range(4, 0, -1):
        for r in range(1 if u >= 3 else 3, 0, -1):
            layer = []
            for s in profiles(u, r):
                stepno += 1
                result = step(jobs, s, stepno, pool)
                if result:
                    layer.append(result)
            print(
                "layer",
                u,
                r,
                "profiles",
                len(layer),
                "added",
                sum(a[1] for a in layer),
                "eliminated",
                sum(a[2] for a in layer),
                flush=True,
            )
    assert len(jobs) == 14 and all(not W and not i[0] for i, W in jobs.items())
    print("joint exact preimages", len(jobs))


if __name__ == "__main__":
    main()
