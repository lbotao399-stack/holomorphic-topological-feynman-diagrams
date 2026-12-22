"""Determinant-order eleven, scalar no-cycle associated term. See README.md."""

import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import (
    combinations,
    combinations_with_replacement,
    pairwise,
    permutations,
    product,
)

# decorated mark (length,charge)
# Cost k-1-c is positive. The odd-odd singleton is counted separately.
M = [(k, c) for k in range(2, 6) for c in (-1, 0, 1) if (k, c) != (2, 1)]


def mark_types(b, start=0):
    yield ()
    for i in range(start, len(M)):
        k, c = M[i]
        # u=k−1−c >=1
        if k - 1 - c <= b:
            for tail in mark_types(b - k + 1 + c, i):
                yield ((k, c),) + tail


def paths(q):
    for ell in range(17, (q + 15) // 2 + 1):
        r = q + 15 - 2 * ell
        for b in range(min(5, r) + 1):
            for w in mark_types(r - b):
                m = r - b - sum(k - 1 - c for k, c in w)
                d = q - ell - sum(k - 1 for k, c in w)
                L = tuple(sorted([k for k, c in w] + ([b] if b else [])))
                assert m == 15 + d + sum(c for k, c in w) - b - ell
                yield ell, b, w, m, d, L


EMPTY = (0,) * 5


@cache
def strips(L, tau=EMPTY):
    if not L:
        return {tau}
    out = set()
    for mu in strips(L[1:], tau):
        for ix in combinations(range(5), L[0]):
            nu = tuple(u + (i in ix) for i, u in enumerate(mu))
            if all(a >= b for a, b in pairwise(nu)):
                out.add(nu)
    return out


@cache
def sh(m):
    return [I for I in combinations(range(8), 5) if sum(I) == 10 + m]


@cache
def kostant(alpha, m, d):
    N = sum(alpha) + m - d
    out = []
    for I in sh(m):
        a = [None] * 4
        for t, i in enumerate(I):
            x = alpha[t] + i - t
            if x < 0 or (a[i // 2] is not None and a[i // 2] != x):
                break
            a[i // 2] = x
        else:
            if None in a:
                assert a.count(None) == 1
                a[a.index(None)] = N - sum(x for x in a if x is not None)
            if sum(a) != N or a[-1] < 0 or any(x < y for x, y in pairwise(a)):
                continue
            J = tuple(i for i in range(8) if i not in I)
            gamma = tuple(a[i // 2] + r + 5 - i for r, i in enumerate(J))
            out.append((tuple(a), I, gamma))
    return out


@cache
def spin(g):
    # Restrict to the principal sl2 on H by taking the trace quotient.
    a = g[0] - g[1]
    b = g[1] - g[2]
    # sl3 representation (a,b)=Sym^a X x Sym^b X* − Sym^(a−1) X x Sym^(b−1) X*
    s = Counter()
    for p, t in [(0, 1), (1, -1)]:
        for x in range(a - p, -1, -2):
            for y in range(b - p, -1, -2):
                for m in range(abs(x - y), x + y + 1):
                    s[m] += t
    return +s


def coupling(g, w):
    s = spin(g)
    for k, c in w:
        if c != 0 and ((k % 2 == 0 and c == 1) or (k % 2 == 1 and c == -1)):
            continue
        # mixed mark 0+1; other mark 1
        t = Counter(s) if c == 0 else Counter()
        for x, u in s.items():
            for m in range(abs(x - 1), x + 2):
                t[m] += u
        s = t
    return s[0]


def allterms(q, n, tau=EMPTY):
    n -= 3
    for ell, b, w, m, d, L in paths(q):
        for mu in sorted(strips(L, tau)):
            alpha = tuple(n - u for u in reversed(mu))
            for a, I, g in kostant(alpha, m, d):
                if V := coupling(g, w):
                    yield ell, b, w, m, d, alpha, a, I, g, V


def parity(p):
    return (-1) ** sum(1 for i, j in combinations(range(len(p)), 2) if p[i] > p[j])


@cache
def segment(k, c, u):
    odd = (k + (c == 0)) % 2
    colours = (-1, 0, 0, 1) if c == 0 else ((0,) if k % 2 == (c == -1) else (-1, 0, 1))
    basis = [
        (tuple(int(i in ix) for i in range(5)), s)
        for ix in combinations(range(5), k)
        for s in colours
    ]
    out = Counter()
    for w in (combinations if odd else combinations_with_replacement)(basis, u):
        r = tuple(sum(y) for y in zip(*(a for a, s in w)))
        h = sum(s for a, s in w)
        out[r, h] += 1
    return out


@cache
def multiplicity(b, w, mu, tau=EMPTY):
    """Weyl alternation for the marks in actual graded permutation symmetry."""
    # sl2 highest spin multiplicities in S_mu of marks
    parts = [segment(k, c, t) for (k, c), t in Counter(w).items()]
    if b:
        parts.append(
            Counter(
                {
                    (tuple(int(i in ix) for i in range(5)), 0): 1
                    for ix in combinations(range(5), b)
                }
            )
        )

    def coeff(v):
        if min(v) < 0:
            return Counter()
        v = tuple(sorted(v, reverse=True))
        if not parts:
            return Counter({0: 1}) if sum(v) == 0 else Counter()
        if v[0] > len(w) + (b > 0):
            return Counter()
        return weights(v, 0)

    @cache
    def weights(v, i):
        if i >= len(parts):
            return Counter({0: 1}) if sum(v) == 0 else Counter()
        out = Counter()
        for (x, k), t in parts[i].items():
            a = tuple(y - z for y, z in zip(v, x))
            if min(a) < 0:
                continue
            for j, o in weights(tuple(sorted(a, reverse=True)), i + 1).items():
                out[j + k] += o * t
        return out

    s = Counter()
    for p in permutations(range(5)):
        v = tuple(x - i + j - tau[j] for i, (x, j) in enumerate(zip(mu, p)))
        for k, o in coeff(v).items():
            s[k] += o * parity(p)
    h = Counter({k: t - s[k + 1] for k, t in s.items() if k >= 0})
    assert all(v >= 0 for v in h.values())
    return +h


def allmult(q, N, tau=EMPTY):
    for ell, b, w, m, d, alpha, a, I, g, v in allterms(q, N, tau):
        mu = tuple(N - 3 - u for u in reversed(alpha))
        h = multiplicity(b, w, mu, tau)
        t = spin(g)
        u = sum(h[k] * t[k] for k in h)
        if u:
            yield ell, b, w, m, d, alpha, a, I, g, h, t, u


def show(x):
    return (
        str(x[0])
        + "."
        + str(x[1])
        + "".join({-1: "O", 0: "T", 1: "B"}[j] + str(i) for i, j in x[2])
        + "_"
        + "".join(map(str, x[6]))
        + "_"
        + "".join(map(str, x[7]))
        + "("
        + str(x[-1])
        + ")"
    )


P = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
assert P in (1009, 1013)


def add(t, k, x):
    if x:
        v = (t.get(k, 0) + x) % P
        if v:
            t[k] = v
        else:
            t.pop(k, None)


def axpy(t, s, k):
    if k:
        for a, v in s.items():
            add(t, a, k * v)


def nullspace(vs):
    """Free column and its kernel vector for sparse columns over F_P."""
    # column reduction with a companion matrix
    piv = {}
    for j, v in enumerate(vs):
        w = dict(v)
        r = {j: 1}
        while w:
            i = min(w)
            if i not in piv:
                z = pow(w[i], -1, P)
                piv[i] = (
                    {k: v * z % P for k, v in w.items()},
                    {k: v * z % P for k, v in r.items()},
                )
                break
            b, c = piv[i]
            v = -w[i]
            axpy(w, b, v)
            axpy(r, c, v)
        else:
            yield j, r


def ep(k, p, q):
    if p <= q:
        if p == q and k % 2 == (p >= 2):
            return (0, 0)
        return (16 * k + 4 * p + q, 1)
    return (16 * k + 4 * q + p, (-1) ** (k + 1 + (p >= 2 and q >= 2)))


def unpack(h):
    return h // 16, h // 4 % 4, h % 4


def marks(k, c):
    return tuple(
        16 * k + 4 * p + q
        for p in range(4)
        for q in range(p, 4)
        if (p < 2) - (q >= 2) == c and ep(k, p, q)[1]
    )


odd = [(i // 16 + (i // 4 % 4 >= 2) + (i % 4 >= 2)) % 2 for i in range(96)]
colour = [1, -1, -1, 1]
weight = [(colour[i // 4 % 4] + colour[i % 4]) // 2 for i in range(96)]


def replace(w, j, h, b):
    # sorted insertion after removing w[j]
    u = 32 * h + b
    i = j
    v = list(w)
    z = 1
    while i > 0 and v[i - 1] > u:
        if odd[h] and odd[v[i - 1] // 32]:
            z = -z
        v[i] = v[i - 1]
        i -= 1
    while i + 1 < len(v) and v[i + 1] < u:
        if odd[h] and odd[v[i + 1] // 32]:
            z = -z
        v[i] = v[i + 1]
        i += 1
    if odd[h] and ((i > 0 and v[i - 1] == u) or (i + 1 < len(v) and v[i + 1] == u)):
        return (), 0
    v[i] = u
    return tuple(v), z


def spatial(w, i, j):
    for t, m in enumerate(w):
        h, b = divmod(m, 32)
        if b >> j & 1 and not b >> i & 1:
            d = b ^ (1 << j) ^ (1 << i)
            sign = (-1) ** (
                (b & ((1 << max(i, j)) - (1 << (min(i, j) + 1)))).bit_count()
            )
            v, z = replace(w, t, h, d)
            if z:
                yield v, sign * z


def clr(w):
    for t, m in enumerate(w):
        h, b = divmod(m, 32)
        k, p, q = unpack(h)
        for x, r in enumerate((p, q)):
            if r == 1 or r == 2:
                u, a = ep(
                    k,
                    (0 if p == 1 else 3) if x == 0 else p,
                    (0 if q == 1 else 3) if x == 1 else q,
                )
                if a:
                    v, z = replace(w, t, u, b)
                    if z:
                        yield v, z * a * (1 if r == 1 else -1)


def highcols(base, gaps):
    """Simple-root power relations in the highest spectator coefficient."""
    for w in base:
        out = {}
        for i in range(4):
            level = {w: 1}
            for _ in range(gaps[i] + 1):
                tmp = {}
                for r, c in level.items():
                    for v, z in spatial(r, i, i + 1):
                        add(tmp, v, c * z)
                level = tmp
                if not level:
                    break
            for v, z in level.items():
                out[i, v] = z
        yield out


@cache
def place(lengths, mu):
    """Exterior jet words with total spatial weight mu."""
    if not lengths:
        return ((),) if not any(mu) else ()
    out = []
    for ix in combinations(range(5), lengths[0]):
        v = tuple(x - (i in ix) for i, x in enumerate(mu))
        if min(v) < 0 or max(v) >= len(lengths):
            continue
        b = sum(1 << i for i in ix)
        for w in place(lengths[1:], v):
            out.append((b,) + w)
    return tuple(out)


@cache
def highest(b, w, mu, gaps):
    count = Counter(w)
    if b:
        count[1, -1] = b
    us = [
        list(combinations_with_replacement(marks(k, c), t))
        for (k, c), t in sorted(count.items())
    ]
    out = []
    # Theta repetitions are ordered exterior products.
    for h0 in product(*us):
        labels = tuple(sorted(sum(h0, ())))
        E = {i for i in range(len(labels) - 1) if labels[i] == labels[i + 1]}
        lengths = tuple(t // 16 for t in labels)
        B = []
        # positions within theta are always ordered. use a combined b-mask.
        blocks = ((b,) + lengths[b:]) if b else lengths
        for masks in place(blocks, mu):
            x = (
                (tuple(1 << i for i in range(5) if masks[0] >> i & 1) + masks[1:])
                if b
                else masks
            )
            if any(x[i] + odd[labels[i]] > x[i + 1] for i in E):
                continue
            B.append(tuple(32 * l + m for l, m in zip(labels, x)))
        for j, h in nullspace(highcols(B, gaps)):
            out.append(
                (B[j], {B[i]: x for i, x in h.items()}, sum(weight[h] for h in labels))
            )
    return out


def inc(w, i, d):
    v = list(w)
    v[i] += d
    return tuple(v)


@cache
def normal(w):
    if w[0] and w[3]:
        x = inc(inc(w, 0, -1), 3, -1)
        t = {}
        for j in [1, 2]:
            axpy(t, normal(inc(inc(x, j, 1), j + 3, 1)), -1)
        return t
    return {w: 1}


@cache
def sym(a):
    return tuple((i, j, a - i - j) for i in range(a + 1) for j in range(a - i + 1))


def Hbasis(g):
    a, b, c = g
    for x, y in product(sym(a - b), sym(b - c)):
        if x[0] * y[0] == 0:
            yield x + y, x[0] - x[2] - y[0] + y[2]


@cache
def Hraise(w):
    """SL2 raising operator on H and H dual, modulo the evaluation polynomial."""
    t = {}
    for i, j, k in [(0, 1, -2), (1, 2, 1), (4, 3, 2), (5, 4, -1)]:
        if w[j]:
            axpy(t, normal(inc(inc(w, j, -1), i, 1)), w[j] * k)
    return t


@cache
def Hmap(w, row, i):
    """Colour Pieri projection to row number row, normalised on the highest vector."""
    if row == 0:
        return normal(inc(w, i, 1))
    a, b = sum(w[:3]), sum(w[3:])
    t = {}
    if row == 1:
        for j, k, c in [((i - 1) % 3, (i + 1) % 3, 1), ((i + 1) % 3, (i - 1) % 3, -1)]:
            if w[j]:
                axpy(t, normal(inc(inc(w, j, -1), k + 3, 1)), w[j] * c * pow(a, -1, P))
    else:
        if w[i + 3]:
            axpy(t, normal(inc(w, i + 3, -1)), w[i + 3] * pow(b, -1, P))
        for j in range(3):
            if w[j] and w[j + 3]:
                x = inc(inc(inc(w, j, -1), j + 3, -1), i, 1)
                axpy(t, normal(x), -w[j] * w[j + 3] * pow(b * (a + b + 1), -1, P))
    return t


def invariants(x, N, tau=EMPTY):
    """Highest spatial vectors, then SL2 invariants using the free-column coordinates."""
    _, b, w, _, _, alpha, _, _, g, Hc, _, u = x
    mu = tuple(N - 3 - r for r in reversed(alpha))
    delta = tuple(x - y for x, y in zip(mu, tau))
    gaps = tuple(min(x - y, z) for x, y, z in zip(tau, tau[1:], delta[1:]))
    B = highest(b, w, delta, gaps)
    assert len(B) == sum((2 * k + 1) * z for k, z in Hc.items()), (show(x), len(B), Hc)
    K = {h[0] for h in B}

    @cache
    def C(i):
        t = {}
        for r, c in B[i][1].items():
            for s, z in clr(r):
                if s in K:
                    add(t, s, c * z)
        return t

    basis = []
    cols = []
    for i, (v, U, h) in enumerate(B):
        for y, k in Hbasis(g):
            if h + k:
                continue
            basis.append((i, y))
            vec = {(v, z): c for z, c in Hraise(y).items()}
            for r, c in C(i).items():
                add(vec, (r, y), c)
            cols.append(vec)
    out = []
    for pivot, f in nullspace(cols):
        vec = {}
        for j, c in f.items():
            i, y = basis[j]
            for m, z in B[i][1].items():
                add(vec, (m, y), c * z)
        i, y = basis[pivot]
        out.append(((B[i][0], y), vec))
    assert all(
        v.get(p, 0) == (i == j)
        for i, (p, z) in enumerate(out)
        for j, (r, v) in enumerate(out)
    )
    assert len(out) == u, (show(x), len(out), u)
    return out


# Twice the symmetric head matrix dual to each traceless label.
S = [((0, 0), (0, -2)), ((0, -1), (-1, 0)), ((2, 0), (0, 0))]


@cache
def convert(h, i):
    k, p, q = unpack(h)
    if k >= 5:
        return ()
    out = []
    for j, t in enumerate((p, q)):
        if t < 2:
            continue
        for r in range(2):
            c = S[i][r][t - 2] * (-1 if j and p < 2 else 1)
            a, z = ep(k + 1, p if j else r, r if j else q)
            if c * z:
                out.append((a, c * z))
    return tuple(out)


def merge(w, j, i):
    for l, t in enumerate(w):
        h, b = divmod(t, 32)
        if b >> j & 1:
            continue
        for h2, a in convert(h, i):
            m, z = replace(w, l, h2, b | (1 << j))
            if z:
                yield m, z * a * (-1) ** (b & ((1 << j) - 1)).bit_count()


def extend(v, k, mu):
    """Spatial Pieri inclusion, returning the five vector components."""
    cols = {k: v}
    for j in reversed(range(k)):
        c = -pow(mu[j] - mu[k] + k - j - 1, -1, P)
        t = {}
        for i in range(j + 1, k + 1):
            for (w, y), x in cols[i].items():
                for m, z in spatial(w, i, j):
                    add(t, (m, y), c * x * z)
        cols[j] = t
    return cols


def outgoing(x, N, v):
    """Leading marked-path differential between consecutive shuffle lengths."""
    alpha, a, I = x[5:8]
    mu = tuple(N - 3 - r for r in reversed(alpha))
    for r, h in enumerate(I):
        if h >= 7 or h + 1 in I or a[h // 2] != a[(h + 1) // 2]:
            continue
        row = h - r
        J = I[:r] + (h + 1,) + I[r + 1 :]
        sign = (-1) ** sum(j - i for i, j in enumerate(I[: r + 1]))
        t = {}
        for j, col in extend(v, 4 - r, mu).items():
            for (w, y), value in col.items():
                for i in range(3):
                    D = Hmap(y, row, i)
                    if not D:
                        continue
                    for q, c in merge(w, j, i):
                        for y1, z in D.items():
                            add(t, (q, y1), sign * value * c * z)
        yield J, t


def group(x):
    ell, b, w = x[:3]
    l = x[6]
    return (ell, l, tuple(sorted([2] * b + [k - c for k, c in w])))


def code(w, y):
    # A fixed row projection of all mark monomials. It gives a lower bound.
    h = 0
    for a in w:
        h = (h * 4099 + a + 1) % 2039
    for a in y:
        h = (h * 23 + a) % 2039
    return h


def image(x, N, v):
    t = {}
    for J, M in outgoing(x, N, v):
        for p, c in M.items():
            add(t, (J, code(*p)), c)
    return t


def cycle_check(x, N, v):
    """Check the full highest vector in each target before the second map."""
    b = defaultdict(dict)
    for J, M in outgoing(x, N, v):
        for (w, y), c in M.items():
            labels = [unpack(x // 32) for x in w]
            theta = sum(k == 1 for k, p, q in labels)
            words = tuple(
                sorted((k, (p < 2) - (q >= 2)) for k, p, q in labels if k > 1)
            )
            key = (theta, words, J)
            add(b[key], (w, y), c)
    return b


def second(x, N, v):
    """The double move from shuffle 12345, indices start at zero."""
    assert (x[0], x[1], x[2], x[6], x[7]) == (
        17,
        2,
        ((2, 0),),
        (9, 8, 8, 7),
        (1, 2, 3, 4, 5),
    )
    assert x[5] == (8, 7, 7, 7, 7) and x[8] == (14, 7, 7)
    print("double move", show(x), "source", len(v))
    for r in range(2):
        T = {}
        for (w, y), c in v.items():
            for i in range(3):
                for u, z in Hmap(y, 1, i).items():
                    for k, t in merge(w, 0, i):
                        add(T, (k, u), z * c * t)
        v = T
        print("step", r + 1, "entries", len(v))
    assert v
    # No incoming first differential at the target. Check closure there as well.
    terms = [x0 for x0 in allmult(28, 11) if group(x0) == group(x)]
    assert len(terms) == 2
    F = {}
    for x0 in terms:
        assert x0[7] == (1, 2, 3, 4, 6) and x0[8] == (14, 9, 7)
        for p, t in invariants(x0, N):
            if p in v:
                axpy(F, t, v[p])
    assert F == v
    out = {}
    for x0 in terms:
        w = {p: c for p, c in v.items() if sum(y // 512 == 1 for y in p[0]) == x0[1]}
        assert w
        for J, T in outgoing(x0, N, w):
            for p, c in T.items():
                add(out, (J, p), c)
    assert not out
    print("double move has rank 1 and its image is closed")


def ranks(N, terms, inc, tau=EMPTY, details=True):
    """Ranks grouped by head excess, paired partition and marked costs."""
    groups = defaultdict(lambda: [[], []])
    for j, W in enumerate((inc, terms)):
        for x in W:
            groups[group(x)][j].append(x)
    rank = []
    residues = []
    for k, (L, T) in sorted(groups.items()):
        V = []
        for x in T:
            for p, v in invariants(x, N, tau):
                V.append((x, p, v))
        A = []
        for x in L:
            for p, v in invariants(x, N, tau):
                full = cycle_check(x, N, v)
                coord = {}
                restored = defaultdict(dict)
                for j, (x1, p1, v1) in enumerate(V):
                    z = (x1[1], x1[2], x1[7])
                    h = full.get(z, {}).get(p1, 0)
                    if h:
                        coord[j] = h
                        axpy(restored[z], v1, h)
                assert dict(restored) == dict(full)
                A.append(coord)
        B = [image(x, N, v) for x, p, v in V]
        for c in A:
            r = {}
            for i, v in c.items():
                axpy(r, B[i], v)
            assert not r
        h = len(A) - len(list(nullspace(A)))
        Z = list(nullspace(B))
        m = len(B)
        if details:
            print(k, "=", h, m, m - len(Z), len(Z) - h, flush=True)
        assert h <= len(Z)
        rank.append((h, m, m - len(Z)))
        if len(Z) > h:
            assert len(V) == 1 and not L
            residues.extend(V)
    total = tuple(map(sum, zip(*rank))) if rank else (0, 0, 0)
    return total, residues


def run(q, N):
    terms = list(allmult(q, N))
    inc = list(allmult(q - 1, N))
    print("prime", P, "q", q, "N", N)
    print(
        "raw profiles",
        len(list(paths(q))),
        "negative d",
        sum(x[4] < 0 for x in paths(q)),
    )
    print("incoming and middle profiles", len(inc), len(terms))
    print("group = head excess, paired rows, mark costs plus one")
    print("entries = incoming, middle, outgoing rank, remaining")
    total, residues = ranks(N, terms, inc)
    print("total", total)
    if q == 25:
        assert total == (0, 15, 15) and not residues
    else:
        assert total == (15, 295, 279) and len(residues) == 1
        for x, p, v in residues:
            second(x, N, v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(25, 10)
    run(27, 11)
