"""Two frozen waves. Exact frame ranks at normal determinant ten.
Run once with --marked and once without, for each indicated prime.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations, product
from math import prod

from flint import nmod_mat

assert __debug__
parser = ArgumentParser()
parser.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
parser.add_argument(
    "--marked",
    action="store_true",
    help="include one unrestricted field, keeping it in the last slot",
)
args = parser.parse_args()
P = args.prime
marked = args.marked
D = 11
AX = range(3)


def adj(x, j, k):
    return tuple(q + (l == j) - (l == k) for l, q in enumerate(x))


def plus(w, v):
    return tuple(i + j for i, j in zip(w, v))


def minus(w, v):
    return tuple(i - j for i, j in zip(w, v))


@cache
def fields(s):
    out = []
    for i in range(-1, s + 2):
        for j in range(-1, s + 2 - i):
            w = (i, j, s - i - j)
            if w[2] < -1 or w.count(-1) > 1:
                continue
            for k in [w.index(-1)] if -1 in w else (0, 1):
                out.append((w, k))
    return out


@cache
def vector(x):
    w, k = x
    a = [0] * 3
    a[k] = 1
    if -1 not in w:
        a[2] = -(w[k] + 1) * pow(w[2] + 1, -1, P) % P
    return tuple(a)


def asvec(w, a):
    assert sum((1 + i) * j for i, j in zip(w, a)) % P == 0
    assert all((i <= -1 or w.count(-1) == 0 or not j % P) for i, j in zip(w, a))
    return tuple(
        ((w, i), a[i] % P) for i in ((w.index(-1),) if -1 in w else (0, 1)) if a[i] % P
    )


@cache
def bracket(x, y):
    w, _k = x
    z, _l = y
    a = vector(x)
    b = vector(y)
    uv = sum(i * j for i, j in zip(a, z))
    vu = sum(i * j for i, j in zip(b, w))
    return asvec(plus(w, z), [i * uv - j * vu for i, j in zip(b, a)])


@cache
def move_one(x, i, j):
    # g_* X, with dg=E_ij
    w, _k = x
    a = vector(x)
    b = [int(l == i) * a[j] - (w[i] + int(l == i)) * a[l] for l in AX]
    # first term y^w+ej a[j], output i, hence weight w+ej-ei.
    return asvec(adj(w, j, i), b)


@cache
def partitions(h, s):
    if not h:
        return [()] if s == 0 else []
    return [
        (i,) + p
        for i in range(1, s // h + 1)
        for p in partitions(h - 1, s - i)
        if not p or p[0] >= i
    ]


@cache
def block(s, h, deficit):
    U = defaultdict(list)

    def rec(X, r, start, cur):
        if not r:
            U[cur].append(X)
            return
        F = fields(s)
        for i in range(start, len(F)):
            f = F[i]
            if cur[0] + f[0][0] + (r - 1) * (s + 1) < h * (s + 1) - deficit:
                continue
            rec(X + (f,), r - 1, i + 1, plus(cur, f[0]))

    rec((), h, 0, (0, 0, 0))
    return U


def key(x):
    return sum(x[0]), x


@cache
def plain(h, w):
    s = sum(w)
    if h < 0 or s < h or w[0] > s + h:
        return []
    out = []
    gap = s + h - w[0]
    for p in partitions(h, s):
        B = [block(e, n, gap) for e, n in Counter(p).items()]
        if not B:
            continue

        def rec(q, T, X, B=B):
            if q == len(B) - 1:
                out.extend(X + z for z in B[q].get(T, ()))
                return
            for a, C in B[q].items():
                rem = minus(T, a)
                if q + 2 == len(B) and rem not in B[-1]:
                    continue
                for c in C:
                    rec(q + 1, rem, X + c)

        rec(0, w, ())
    return out


@cache
def basis(h, w):
    if not marked:
        return plain(h, w)
    s = sum(w)
    if h < 0 or s < h - 1 or w[0] > s + h + 1:
        return []
    out = []
    for j in range(-1, s - h + 1):
        for y in fields(j):
            out.extend(z + (y,) for z in plain(h, minus(w, y[0])))
    return out


def insert(t, y):
    v = key(y)
    for k, t0 in enumerate(t):
        if t0 == y:
            return None, 0
        if key(t0) > v:
            return t[:k] + (y,) + t[k:], (-1) ** k
    return t + (y,), (-1) ** len(t)


def boundary(t):
    out = Counter()
    for i, j in combinations(range(len(t)), 2):
        for z, a in bracket(t[i], t[j]):
            if not marked:
                b, c = insert(t[:i] + t[i + 1 : j] + t[j + 1 :], z)
            elif j == len(t) - 1:
                b = t[:i] + t[i + 1 : j] + (z,)
                c = (-1) ** (j - 1)
            else:
                b, c = insert(t[:i] + t[i + 1 : j] + t[j + 1 : -1], z)
                if c:
                    b = b + (t[-1],)
            if c:
                out[b] += (-1) ** (i + j) * c * a
    return {x: a % P for x, a in out.items() if a % P}


@lru_cache(50)
def diff(h, w):
    B = basis(h, w)
    C = basis(h - 1, w)
    idx = {x: i for i, x in enumerate(C)}
    return [{idx[y]: a for y, a in boundary(t).items()} for t in B]


def sub(d, u, A):
    for x, a in A.items():
        c = (d.get(x, 0) - u * a) % P
        if c:
            d[x] = c
        elif x in d:
            del d[x]


def step(d, piv):
    while d:
        key = min(d)
        if key not in piv:
            u = pow(d[key], -1, P)
            piv[key] = {x: a * u % P for x, a in d.items()}
            return key
        sub(d, d[key], piv[key])
    return None


def span(L):
    piv = {}
    for y in sorted(L, key=len):
        step(dict(y), piv)
    return piv


def transpose(L, n):
    R = [{} for _ in range(n)]
    for i, z in enumerate(L):
        for j, x in z.items():
            R[j][i] = x
    return R


def support(E, n):
    col = []
    for i in range(n):
        if i in E:
            continue
        d = {i: 1}
        for j, p in sorted(E.items(), reverse=True):
            u = -sum(a * d.get(x, 0) for x, a in p.items()) % P
            if u:
                d[j] = u
        col.append(d)
    return col


@cache
def cohom(h, w):
    # chain quotient cycles and cochain representatives.
    B = basis(h, w)
    n = len(B)
    if n == 0:
        return [], []
    up = span(diff(h + 1, w))
    dw = span(transpose(diff(h, w), len(basis(h - 1, w))))

    # Set coordinates on incoming pivots to zero.
    # Add those equations first and row-reduce both blocks.
    def orth(A, B):
        F = {i: {i: 1} for i in A}
        for x in B.values():
            assert step(x.copy(), F) is not None
        return support(F, n)

    X = orth(dw, up)
    Y = orth(up, dw)

    def actual(L):
        return [{B[i]: v for i, v in d.items()} for d in L]

    return actual(X), actual(Y)


@lru_cache(80000)
def move(t, i, j, N):
    # N identifies the active wave; zero on the extra covector
    u, v, X = t
    out = Counter()
    if u == j and N != 1:
        out[(i, v, X)] += 1
    if v == j and N != 2:
        out[(u, i, X)] += 1
    for l, x in enumerate(X):
        for z, a in move_one(x, i, j):
            if not marked:
                S, c = insert(X[:l] + X[l + 1 :], z)
            elif l == len(X) - 1:
                S, c = X[:-1] + (z,), (-1) ** l
            else:
                S, c = insert(X[:l] + X[l + 1 : -1], z)
                if c:
                    S = S + (X[-1],)
            if c:
                out[u, v, S] += a * c * (-1) ** l
    return {k: a % P for k, a in out.items() if a % P}


def acts(t, i, js, N):
    A = {t: 1}
    for j in js:
        B = Counter()
        for x, a in A.items():
            for y, b in move(x, i, j, N).items():
                B[y] += a * b
        A = {k: a % P for k, a in B.items() if a % P}
    return A


def wt(X):
    return tuple(sum(x[0][i] for x in X) for i in AX)


def rank(B):
    return nmod_mat(B, P).rank() if B and B[0] else 0


def states(h, s, q):
    p = 3 * D + 1 - s - q
    lens = (1, p, q)
    for u, v in product((0, 2), (0, 1)):
        w = tuple(D - l + int(i == u) + int(i == v) for i, l in enumerate(lens))
        yield u, v, w


def base(h, s, q):
    return [(u, v, y) for u, v, w in states(h, s, q) for y in basis(h, w)]


def extra(t, i, step):
    u, v, X = t
    w = wt(X)
    out = Counter()
    for k, x in enumerate(X[:-1] if marked else X):
        if sum(x[0]) != step:
            continue
        Y = X[:k] + X[k + 1 :]
        e = D - w[i] + x[0][i] + int((v if i == 1 else u) == i)
        for a, d in enumerate(vector(x)):
            if not d:
                continue
            alpha = list(adj(x[0], a, 9))
            term = []
            if i == a:
                term.append(((u, v, Y), alpha, 1))
            b = u if i == 1 else v
            if a != i and alpha[b]:
                term.append(
                    (
                        (a, v, Y) if i == 1 else (u, a, Y),
                        list(adj(alpha, 9, b)),
                        -alpha[b],
                    )
                )
            for y, A, c in term:
                js = [l for l, p in enumerate(A) for _ in range(p) if i != l]
                s = prod(e - l for l in range(A[i])) * c * d * (-1) ** (1 + k)
                if not s:
                    continue
                for key, x0 in acts(y, i, js, i).items():
                    out[key] += s * x0
    return {k: a % P for k, a in out.items() if a % P}


def pair(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(v * b.get(k, 0) for k, v in a.items()) % P


def preimage(h, s, q, C):
    # d0F=C. C is dict on cochains computed in frame.
    F = {}
    for u, v, w in states(h, s, q):
        B = basis(h, w)
        rows = diff(h + 1, w)
        E = {}
        for t, a in sorted(zip(basis(h + 1, w), rows), key=lambda x: len(x[1])):
            d = a.copy()
            r = C.get((u, v, t), 0) % P
            if r:
                d[len(B)] = r
            k = step(d, E)
            assert k != len(B), (h, s, q, u, v, w, k)
        c = {}
        for i, r in sorted(E.items(), reverse=True):
            val = (r.get(len(B), 0) - sum(c.get(k, 0) * a for k, a in r.items())) % P
            if val:
                c[i] = val
                F[u, v, B[i]] = val
    return F


def apply(h, s, q, C, i, step):
    return {
        t: z
        for t in base(h + 1, s + step, q - step * int(i == 2))
        if (z := pair(extra(t, i, step), C))
    }


# Rational highest weights with a verified nonzero pairing in five-witness.py.
H = {
    (4, False): [(10, -2, -2)],
    (5, False): [
        (10, 0, -3),
        (10, 0, -2),
        (10, 2, -4),
        (11, 0, -3),
        (12, 0, -4),
        (14, -2, -3),
    ],
    (4, True): [(k, -2, -3) for k in (10, 11, 12)],
}


def multiplicity(lam, w):
    """Weight multiplicity by the determinant-shifted GL(3) branching rule."""
    if sum(lam) != sum(w):
        return 0
    a, b, _c = sorted(w, reverse=True)
    return max(0, min(lam[0], a + b - lam[2]) - max(lam[1], a + b - lam[1], a, b) + 1)


@cache
def verify(h, s, q, floor=10):
    for u, v, w in states(h, s, q):
        if w[0] < floor:
            continue
        n = sum(multiplicity(a, w) for a in H[h, marked])
        X, Y = cohom(h, w)
        assert n == len(X) == len(Y), (h, s, q, w, n, len(X))
        if X:
            assert rank([[pair(x, y) for x in X] for y in Y]) == n


def columns(h, s):
    # Both Taylor orders are at most 11+h+marked+1 in the frame.
    top = D + h + int(marked) + 1
    out = []
    for q in range(3 * D + 1 - s - top, top + 1):
        verify(h, s, q)
        C = []
        for u, v, w in states(h, s, q):
            for x in cohom(h, w)[0]:
                C.append((q, {(u, v, t): a for t, a in x.items()}))
        if C:
            print("columns", h, s, q, len(C), flush=True)
        out += C
    return out


def rows(h, s, q, floor=10):
    # Every chain used must lift over the integers localized at the prime.
    verify(h, s, q, floor)
    out = []
    for u, v, w in states(h + 1, s, q):
        if w[0] < floor:
            continue
        for y in cohom(h + 1, w)[1]:
            out.append({(u, v, t): a for t, a in y.items()})
    return out


def add_scaled(A, B, c):
    for x, y in B.items():
        a = (A.get(x, 0) + c * y) % P
        if a:
            A[x] = a
        else:
            A.pop(x, None)


def correction(h, s, q, X):
    # Positive solution here. Use its negative in the next equation.
    return tuple(
        preimage(h, s + 1, q - (i == 2), apply(h, s, q, X, i, 1)) for i in (1, 2)
    )


def project(Y, i, step, L):
    # Collect the adjoint action on each cycle just once.
    if not L:
        return
    for r, y in enumerate(Y):
        A = {}
        for t, x in y.items():
            add_scaled(A, extra(t, i, step), x)
        for X, c, col in L:
            col[r] = (col[r] + c * pair(A, X)) % P


def joint(h, s, targets):
    C = [(q, X, *correction(h, s, q, X)) for q, X in columns(h, s)]
    E = columns(h, s + 1)
    M = []
    for r in targets:
        Y = rows(h, s + 2, r)
        L = defaultdict(list)
        A = [[0] * len(Y) for _ in range(len(C) + len(E))]
        for (q, X, a, b), v in zip(C, A):
            if q - r in (0, 2):
                L[1 + (q - r) // 2, 2].append((X, 1, v))
            for j, T in [(q, a), (q - 1, b)]:
                if j - r in (0, 1):
                    L[1 + j - r, 1].append((T, -1, v))
        for (q, X), v in zip(E, A[len(C) :]):
            if q - r in (0, 1):
                L[1 + q - r, 1].append((X, 1, v))
        for (i, step), terms in L.items():
            project(Y, i, step, terms)
        M.extend(map(list, zip(*A)))
        print(
            "joint rows",
            h,
            s + 2,
            r,
            len(Y),
            rank([x[len(C) :] for x in M]),
            rank(M),
            flush=True,
        )
    print("joint", len(C), len(E), len(M), rank(M))
    assert rank([x[len(C) :] for x in M]) == len(E)
    assert rank(M) == len(C) + len(E) - int(not marked)


def first(h, s, targets, floor=10):
    X = columns(h, s)
    M = []
    for r in targets:
        Y = rows(h, s + 1, r, floor)
        A = [[0] * len(Y) for _ in X]
        for drop in (0, 1):
            project(
                Y, drop + 1, 1, [(x, 1, v) for (q, x), v in zip(X, A) if q == r + drop]
            )
        M.extend(map(list, zip(*A)))
        print("first rows", h, s + 1, r, len(Y), rank(M), flush=True)
    assert rank(M) == len(X)
    print("first", len(X), len(M), rank(M))


if __name__ == "__main__":
    print("marked", int(marked))
    if marked:
        joint(4, 5, range(12, 16))
        first(4, 7, range(11, 16), 11)
    else:
        first(4, 6, [14])
        joint(5, 7, range(8, 17))
