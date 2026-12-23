"""Exact polynomial reductions and modular top maps for the tangent-conic test."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product

from sympy import Matrix, Poly, expand, integrate, symbols

u, v, w, z = symbols("u v w z")
a, b, c, A, B, C, L, P, J = pars = symbols("a b c A B C L P J")
y = (u, v, w)
vars = (*y, z)
F = u**2 * w + u * v**2
Q = (
    F
    + a * w**3
    + b * v * w**2
    + c * u * w**2
    + z * (A * w**2 + B * v * w + C * u * w)
    + z * z * (L * w + P * v + J * u)
)


def D(f):
    return (4 * u * f.diff(u) + v * f.diff(v) - 2 * w * f.diff(w)) / 6


def U(f):
    return u * f.diff(v) - 2 * v * f.diff(w)


def e(k):
    return z**k * Q.diff(z) + k * z ** (k - 1) * (Q - D(Q))


# Degree-one power of the moving potential.
def y1(k):
    po = k * z ** (k - 1) if k else 0
    g = z**k * Q.diff(z) + po * (Q - D(Q)) / 2
    return Q * g - integrate(g, u) * Q.diff(u) / 2


def zcur(k):
    return z**k * U(Q)


def sym(n, r=4):
    if r == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for j in sym(n - i, r - 1):
            yield (i, *j)


# Subtract the u-antiderivative of the divergence.
def raw(n):
    for ex in sym(n - 2):
        t = vars[0] ** ex[0] * vars[1] ** ex[1] * vars[2] ** ex[2] * vars[3] ** ex[3]
        for i in y:
            if i == u and ex[0]:
                continue
            yield t * Q.diff(i) - integrate(t.diff(i), u) * Q.diff(u)


def kern(n):
    vals = [e(n - 2)]
    if n >= 5:
        vals.append(y1(n - 5))
    if n == 8:
        g = Q.diff(z)
        vals.append(
            Q**2 * g - Q.diff(u) * integrate(Q * g + Q.diff(u) * integrate(g, u) / 4, u)
        )
    vals.append(zcur(n - 3))
    if n >= 6:
        vals.append(F * zcur(n - 6))
    return vals


@cache
def matrix(n, node=False):
    global Q
    original = Q
    if node:
        Q = u * v * w + u**3 + v**3 + z * A * w**2 + z * z * L * w
    ns = list(sym(n))[1:]
    loc = {t: i for i, t in enumerate(ns)}

    def vector(f):
        p = Poly(f, *vars)
        V = Matrix.zeros(len(ns), 1)
        for h, r in p.terms():
            if h in loc:
                V[loc[h]] = r
        return V

    X = [s * w ** (j - 1) * z ** (n - j) for j in range(1, n + 1) for s in (w, v, u)]
    B = Matrix.hstack(*map(vector, raw(n)))
    if node:
        B = B.row_join(vector(e(3)))
    Q0 = dict.fromkeys(pars, 0)
    D0 = B.xreplace(Q0)
    piv = D0.rref()[1]
    if node:
        ext = Matrix.hstack(D0, Matrix.eye(len(ns))).rref()[1]
        X = [
            u**r * v**s * w**t * z**k
            for i in ext[len(piv) :]
            for r, s, t, k in [ns[i - D0.cols]]
        ]
    assert len(piv) == len(ns) - len(X)
    G = Matrix.hstack(B[:, list(piv)], *map(vector, X))
    M0 = G.xreplace(Q0)
    Mi = M0.inv()
    K = Matrix.hstack(*map(vector, [y1(0)] if node else kern(n)))
    assert K.xreplace(Q0).is_zero_matrix
    M = Mi * (G - M0)
    first = Mi * K
    out = first
    j = 0
    while not first.is_zero_matrix:
        first = -(M * first).applyfunc(expand)
        out = out + first
        j += 1
        assert j < 20
    out = out[-len(X) :, :].applyfunc(expand)
    # The trailing rows project to the three ordinary families.
    Q = original
    print(
        "node" if node else "tangent",
        n,
        "rows",
        len(ns),
        "split",
        len(piv),
        "left",
        out.shape,
        flush=True,
    )
    if node:
        for r, val in zip(X, out):
            if val:
                print(r, val)
        assert out[X.index(w**4 * z)] == 3 * A**2 / 2
        assert out[X.index(w**3 * z**2)] == -42 * A**3 + 21 * A * L / 4
        assert out[X.index(w**2 * z**3)] == -1890 * A**4 + 207 * A**2 * L / 2 + 3 * L**2
    else:
        # q-number deficit is the monomial weight. The other grading is the z exponent.
        for i in range(out.rows):
            for j, (h, q) in enumerate(fields(n - 3)):
                for ex, t in Poly(out[i, j], *pars).terms():
                    if not t:
                        continue
                    assert (
                        sum((r // 3) * a for r, a in enumerate(ex))
                        == n - 1 - i // 3 - h
                    )
                    assert (
                        sum((4 - r % 3) * a for r, a in enumerate(ex)) == 4 - i % 3 + q
                    )
    return out


prime = 1009


@cache
def mons(h, w, cut, j=0):
    # Five bits per exponent. The largest h is 12 and each actual
    # coefficient weight is at most 4*12, with all costs positive here.
    if h == w == 0:
        return (0,)
    if w < 0 or h < 0:
        return ()
    return tuple(
        m + 32**i
        for i in range(j, 9)
        if not (cut >> i) & 1
        for m in mons(h - i // 3, w - 4 + i % 3, cut, i)
    )


def toterms(row):
    for i, col in enumerate(row):
        if col == 0:
            continue
        for ex, t in Poly(col, *pars).terms():
            v = Fraction(t)
            yield (
                i,
                sum(x * 32**j for j, x in enumerate(ex)),
                v.numerator * pow(v.denominator, -1, prime) % prime,
            )


def fields(c):
    for j in range((c + 1) // 3 + 1):
        yield c - 3 * j, 4 * j
    for j in range(c // 3 + 1):
        yield c - 3 * j, 4 * j + 1


# Choose the other vector arguments, insert one column and alternate.
def build(cs, partial=False):
    counts = {c: cs.count(c) for c in sorted(set(cs))}
    labels = sorted(counts)
    Gs = {i: list(fields(i)) for i in labels}

    def factors(skip=None):
        for ls in product(
            *(combinations(range(len(Gs[c])), counts[c] - (c == skip)) for c in labels)
        ):
            h, w = map(sum, zip(*(Gs[c][i] for c, x in zip(labels, ls) for i in x)))
            yield ls, h, w

    slots = {x: (h, w) for x, h, w in factors()}
    funcs = []
    for idx, c in enumerate(labels):
        R = matrix(c + 3)
        assert R.shape == (3 * (c + 3), len(Gs[c]))
        for i in range(3 * (c + 3)):
            j = i // 3 + 1
            row = list(toterms(R[i, :]))
            if not row:
                continue
            for x, h, w in factors(c):
                if (
                    partial in (1, 2, 3)
                    and c == 2
                    and x[0] == (1,)
                    and x[1] == (2,)
                    and x[2][0] in (2, 3)
                ):
                    continue
                # For partial = 2 or 3 also omit the chosen cusp rows.
                if (
                    partial in (2, 3)
                    and c == 2
                    and j < partial
                    and x[1][0] in (0, 2)
                    and x[2][0] in (0, 2)
                ):
                    continue
                # For the 1233 profile omit values only modulo the indicated ideals.
                transverse = partial == 5 and all(
                    min(group, default=4) >= threshold
                    for group, threshold in zip(x, (1, 2, 2))
                )
                cusp = (
                    partial == 5
                    and c == 3
                    and j <= 2
                    and x[1][0] in (0, 2)
                    and x[2][0] in (0, 2)
                )
                out = []
                for slot, m, k in row:
                    if slot in x[idx]:
                        continue
                    g = x[:idx] + (tuple(sorted(x[idx] + (slot,))),) + x[idx + 1 :]
                    if sum(t < slot for t in x[idx]) % 2:
                        k = prime - k
                    out.append((g, m, k))
                if out:
                    funcs.append((h + c + 3 - j, w - 4 + i % 3, out, transverse, cusp))
    return slots, sorted(funcs, key=lambda s: len(s[2]))


def rank(x, H, W, cut=0, show=True, partial=False):
    # cut=4 means c=0. cut=7 means a=b=c=0.
    assert max(W + w for _, w in x[0].values()) < 64
    slots, funcs = x
    ids = {}
    for g, (h, w) in slots.items():
        ids[g] = {
            m: i
            for i, m in enumerate(
                mons(H - h, W + w, cut), sum(len(v) for v in ids.values())
            )
        }
    n = sum(len(v) for v in ids.values())
    piv = [None] * n
    got = 0
    mask = sum(31 << (5 * j) for j in range(9) if cut >> j & 1)
    nonneutral = sum(31 << (5 * i) for i in (0, 1, 3, 4, 6, 7))
    for h, w, out, transverse, cusp in funcs:
        active = [(ids[g], s, k) for g, s, k in out if not s & mask]
        if not active:
            continue
        for m in mons(H - h, W + w, cut):
            if transverse and not m & nonneutral:
                continue
            if cusp and m < 32**3:
                continue
            col = {lookup[m + s]: k for lookup, s, k in active}
            while col:
                i = min(col)
                z = col.pop(i)
                base = piv[i]
                if base is None:
                    mul = -pow(z, -1, prime)
                    piv[i] = [(j, k * mul % prime) for j, k in col.items()]
                    got += 1
                    break
                for j, k in base:
                    r = (col.get(j, 0) + k * z) % prime
                    if r:
                        col[j] = r
                    else:
                        col.pop(j, None)
            if got == n:
                break
        if got == n:
            break
    expected = 0
    if partial:
        assert not cut
        only_neutral = 0b011011011  # leave c,C,J
        for g, (h, w) in slots.items():
            if partial in (4, 5):
                count = sum(
                    sum(i >= threshold for i in group)
                    for group, threshold in zip(g, (1, 2, 2))
                )
                if count == 4 or (count == 3 and partial == 5):
                    expected += len(mons(H - h, W + w, only_neutral))
                if count == 4 and partial == 5:
                    for i in (0, 1, 3, 4, 6, 7):
                        expected += len(
                            mons(H - h - i // 3, W + w - 4 + i % 3, only_neutral)
                        )
            elif g[0] == (1,) and 2 in g[1] and g[2][0] in (2, 3):
                expected += len(mons(H - h, W + w, only_neutral))
    if show:
        print(H, W, n, got, n - got, flush=True)
    assert n - got == expected
    return n


if __name__ == "__main__":
    matrix(5, True)
    restriction = dict.fromkeys((a, b, A, B, L, P), 0)
    for n in range(4, 7):
        R = matrix(n).xreplace(restriction)
        assert R[:, (1 if n == 4 else 2) :].is_zero_matrix
        if n == 6:
            assert all(
                sum(ex) - ex[2] >= 2
                for v00 in matrix(n)[:, 3]
                for ex, coeff in Poly(v00, *pars).terms()
                if coeff
            )
        if n == 5:
            linear = [
                expand(
                    sum(
                        coeff
                        * c ** ex[2]
                        * next(
                            var for idx, var in enumerate(pars) if idx != 2 and ex[idx]
                        )
                        for ex, coeff in Poly(entry, *pars).terms()
                        if coeff and sum(ex) - ex[2] == 1
                    )
                )
                for entry in matrix(n)[:, 1]
            ]
            assert linear == [0] * 11 + [
                10 * L * c / 7 - 20 * J * c**2 / 7,
                0,
                0,
                7 * A * c / 11 - 28 * C * c**2 / 55,
            ]
            assert all(R[i, j] == 0 for i in range(15) for j in range(2) if i % 3 != 2)
            assert [R[i, 0] for i in range(2, 15, 3)] == [3 * J, 3 * C, 3 * c, 0, 0]
            assert (
                expand(
                    R[14, 1] * (C**9 / c + 1100 * C**7 * J / 333)
                    - 196 * C**8 * R[11, 1] / 333
                )
                == 0
            )
            print("quintic vertical", [R[i, 1] for i in range(2, 15, 3)])
    for prime in (1009, 1013):
        print("prime", prime)
        first = build((1, 2, 2, 3))
        print("four fields. H W dimension rank deficit")
        for H, W in product(range(10, 13), range(10, 15)):
            rank(first, H, W)
        restricted = build((1, 2, 2, 3), partial=True)
        print("four fields. omitted triples. H W dimension rank projected dimension")
        for H, W in product(range(10, 13), range(10, 16)):
            rank(restricted, H, W, partial=True)
        print("four fields. omitted transverse and cusp triples at h=10")
        both = build((1, 2, 2, 3), partial=2)
        for W in range(10, 16):
            rank(both, 10, W, partial=True)
        second = build((2, 3, 4))
        print("three fields. a=b=c=0")
        for H in (10, 11):
            hi = max(4 * (H - h) - w for h, w in second[0].values())
            assert hi < 48
            n = sum(rank(second, H, W, 7, False) for W in range(10, hi + 1))
            print(H, "W=10 through", hi, "summed dimension and rank", n)
        print("three fields. c=0")
        for H, W in product((10, 11), range(10, 14)):
            rank(second, H, W, 4)
