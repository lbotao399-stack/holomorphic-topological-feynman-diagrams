"""Exact polynomial CE tests on residual symmetry ghosts, at g=1."""

from itertools import combinations
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction as Fr

N = 5
ix = range(N)
pairs = list(combinations(ix, 2))

# Ghost ring. Coefficient indices use basis components, indexed from zero in code.
# R,B,v odd, q even; SL is suppressed by equivariance. Keep dA for Jacobi checks.
names = (
    [f"R{i + 1}" for i in ix]
    + [f"B{i + 1}{j + 1}" for i, j in pairs]
    + [f"v{i + 1}" for i in ix]
    + [f"q{i + 1}{j + 1}" for i, j in pairs]
    + [f"S{i}" for i in range(32)]
)


@lru_cache(None)
def sign(x, y):
    return (-1) ** sum(
        (y & ((1 << k) - 1)).bit_count() for k in range(x.bit_length()) if x >> k & 1
    )


class P(dict):
    def __init__(self, t=0):
        if isinstance(t, dict):
            super().__init__(t)
        else:
            super().__init__({(0, ()): t} if t else {})

    def __add__(self, b):
        if not isinstance(b, P):
            b = P(b)
        if not b:
            return self
        if not self:
            return b
        t = P(self)
        for k, u in b.items():
            t[k] = t.get(k, 0) + u
            if t[k] == 0:
                del t[k]
        return t

    __radd__ = __add__

    def __neg__(self):
        return P({k: -u for k, u in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if not isinstance(b, P):
            return P({k: u * b for k, u in self.items()}) if b else P()
        if not self or not b:
            return P()
        t = P()
        for (x, r), a in self.items():
            for (y, s), b0 in b.items():
                if x & y:
                    continue
                k = (x | y, tuple(sorted(r + s)))
                t[k] = t.get(k, 0) + a * b0 * sign(x, y)
                if t[k] == 0:
                    del t[k]
        return t

    __rmul__ = __mul__

    def __truediv__(self, b):
        return self * Fr(1, b)

    def __str__(self):
        def word(k):
            x, r = k
            return " ".join(
                [names[i] for i in range(20) if x >> i & 1] + [names[i] for i in r]
            )

        return (
            " + ".join(f"{self[k]} {word(k)}" for k in sorted(self)[:5])
            + (f"  ... ({len(self)} total)" if len(self) > 5 else "")
            or "0"
        )

    def d(self, dR, dB, dq, dv=None):
        derivative = dR + list(dB.values()) + (dv or [P()] * 5) + list(dq.values())
        out = P()
        for (x, r), a in self.items():
            for i in range(20):
                if x >> i & 1:
                    out += derivative[i] * P({(x ^ (1 << i), r): a * sign(1 << i, x)})
            for j, i in enumerate(r):
                out += derivative[i] * P({(x, r[:j] + r[j + 1 :]): a})
        return out


def var(i):
    return P({(1 << i, ()): 1} if i < 20 else {(0, (i,)): 1})


R = [var(i) for i in ix]
B = {ij: var(i + 5) for i, ij in enumerate(pairs)}
v = [var(15 + i) for i in ix]
q = {ij: var(i + 20) for i, ij in enumerate(pairs)}
zero = [P() for _ in ix]
zero2 = {ij: P() for ij in pairs}


def unit(k):
    return [P(int(i == k)) for i in ix]


def coeff(F, i, j):
    return F[i, j] if i < j else -F[j, i] if j < i else P()


def contraction(X, F):
    return [sum(X[j] * coeff(F, j, i) for j in ix) for i in ix]


def wedge(a, b):
    return {(i, j): a[i] * b[j] - a[j] * b[i] for i, j in pairs}


perms = {
    i: [
        (
            left,
            right,
            sign(1 << i, 31 ^ (1 << i))
            * sign(sum(1 << k for k in left), sum(1 << k for k in right)),
        )
        for left in pairs
        for right in pairs
        if len({i, *left, *right}) == 5
    ]
    for i in ix
}


def sharp(U, V):
    return [sum(U[left] * V[right] * s for left, right, s in perms[i]) for i in ix]


def lie(A, F):
    # A[i][j]=∂_jX^i
    return {
        (i, j): sum(A[k][i] * coeff(F, k, j) + A[k][j] * coeff(F, i, k) for k in ix)
        for i, j in pairs
    }


def H(k):
    H1 = wedge(R, contraction(unit(k), B))
    return {ij: R[k] * B[ij] + H1[ij] / 2 for ij in pairs}


def Y(k, row):
    return sharp(B, wedge(contraction(unit(k), B), contraction(unit(row), B)))


D_H = [H(k) for k in ix]
D2_Y = [[Y(k, row) for row in ix] for k in ix]
XqB = sharp(q, B)
U = contraction(XqB, B)
dB0 = {ij: c / 2 for ij, c in wedge(R, R).items()}


# Compare by monomial. A tuple of two sparse polynomials asks for first/second.
def ratio(k, pairs0, wanted):
    ratios = Counter()
    for i, (x, y) in enumerate(pairs0):
        for m in set(x) | set(y):
            ratios[Fr(x.get(m, 0), y[m]) if m in y else None] += 1
    if set(ratios) != {wanted}:
        raise AssertionError((k, ratios, wanted))
    print(k, str(wanted), "on", sum(ratios.values()), "monomials")


def report(k, row):
    row = list(row)
    for i, x in enumerate(row):
        if x:
            raise AssertionError((k, i, str(x)))
    print(k, "zero in", len(row), "components")


def jets(k=0):
    y = D2_Y[k][k]
    y1 = [[D2_Y[k][j][i] * 2 for j in ix] for i in ix]
    h = D_H[k]
    lyq = lie(y1, q)
    lyh = lie(y1, h)
    ratio(
        "coefficient of Y",
        [(8 * r, x.d(zero, dB0, zero2)) for r, x in zip(sharp(h, h), y)],
        4,
    )
    ratio(
        "coefficient of the new ternary term",
        [(-lyq[ij], h[ij].d(U, zero2, zero2)) for ij in pairs],
        -4,
    )
    report("d_H(RR)", [h[ij].d(zero, dB0, zero2) for ij in pairs])
    report("L_Y H", [lyh[ij] + sum(y[i] * D_H[i][ij] for i in ix) for ij in pairs])
    report("Y∂Y", [sum(y[i] * y1[j][i] for i in ix) for j in ix])
    report("divergence of Y", [sum(y1[i][i] for i in ix)])
    report(
        "closure of H",
        [D_H[i][j, k] - D_H[j][i, k] + D_H[k][i, j] for i, j, k in combinations(ix, 3)],
    )
    if y[4] != 6 * B[0, 1] * B[0, 2] * B[0, 3]:
        raise AssertionError("wrong Y component")
    print("Y(e_1)⁵", y[4])
    missed = lyq[0, 1].get(
        (sum(1 << i for i in (5, 6, 7)), (20 + pairs.index((1, 4)),)), 0
    )
    if missed != -12:
        raise AssertionError(("four-input witness", missed))
    print("L_Y q test coefficient", missed)


def jacobi():
    dA = [
        [
            4 * sharp(q, D_H[j])[i] - 8 * sum(v[k] * D2_Y[k][j][i] for k in ix)
            for j in ix
        ]
        for i in ix
    ]
    dq = {ij: -4 * sum(v[k] * D_H[k][ij] for k in ix) for ij in pairs}
    dR = [-4 * x for x in U]
    dB = dB0
    report("trace dA", [sum(dA[i][i] for i in ix)])
    report(
        "Jacobi R", [dR[i].d(dR, dB, dq) - sum(dA[k][i] * R[k] for k in ix) for i in ix]
    )
    aB = lie(dA, B)
    report("Jacobi B", [dB[ij].d(dR, dB, dq) - aB[ij] for ij in pairs])
    dv = [x / 2 for x in sharp(q, q)]
    aq = lie(dA, q)
    report("Jacobi q", [dq[ij].d(dR, dB, dq, dv) - aq[ij] for ij in pairs])
    report("Jacobi A", [dA[i][j].d(dR, dB, dq, dv) for i in ix for j in ix])
    report(
        "Jacobi v",
        [dv[i].d(dR, dB, dq, dv) + sum(dA[i][j] * v[j] for j in ix) for i in ix],
    )
    db = sum(v[i] * v[j] * q[i, j] for i, j in pairs)
    report("Jacobi center", [db.d(dR, dB, dq, dv)])


def upper_form(F, deg):
    return {
        tuple(i for i in ix if i not in left): sign(
            sum(1 << i for i in left), sum(1 << i for i in ix if i not in left)
        )
        * c
        for left, c in F.items()
    }


def lower_form(F, deg):
    return {
        tuple(i for i in ix if i not in left): sign(
            sum(1 << i for i in ix if i not in left), sum(1 << i for i in left)
        )
        * c
        for left, c in F.items()
    }


def left_interior(a, S):
    out = defaultdict(P)
    for left, s in S.items():
        for right, u in a.items():
            if set(right) <= set(left):
                K = tuple(i for i in left if i not in right)
                out[K] += (
                    u * s * sign(sum(1 << i for i in right), sum(1 << i for i in K))
                )
    return dict(out)


def col(u):
    return {(i,): x for i, x in enumerate(u)}


def gamma(index, spin):
    # Basis order L, dual L, e_0. Physical matrices Γ_i=∧, Γ_bar=2ι, Γ_t=P.
    out = {}
    for mask, a in spin.items():
        if index == 10:
            out[mask] = (-1) ** mask.bit_count() * a
        elif index < 5 and not mask & (1 << index):
            out[mask | (1 << index)] = sign(1 << index, mask) * a
        elif 5 <= index < 10 and mask & (1 << (index - 5)):
            bit = 1 << (index - 5)
            out[mask ^ bit] = 2 * sign(bit, mask) * a
    return out


def spinpair(s, t):
    out = P()
    for mask, u in s.items():
        j = mask.bit_count()
        other = 31 ^ mask
        if other in t:
            out += (-1) ** (j * (j + 1) // 2) * sign(mask, other) * u * t[other]
    return out


def bilinears(s):
    # The symmetric part of the two-generator product pairs to zero.
    directions = range(11)
    lower = [spinpair(s, gamma(i, s)) for i in directions]
    vec = [x / 2 for x in lower[5:10] + lower[:5] + lower[10:]]
    form = [
        [spinpair(s, gamma(i, gamma(j, s))) for j in directions] for i in directions
    ]
    return vec, form


def membrane(s3, s4, s5):
    directions = range(11)
    # Verify closure of the M2 cocycle before twisting, with all 32 spinor variables.
    m, f = bilinears({k: var(k + 30) for k in range(32)})
    report("M2 Fierz", [sum(m[i] * f[i][j] for i in directions) for j in directions])
    report(
        "M2 antisymmetry",
        [f[i][j] + f[j][i] for i in directions for j in directions if i <= j],
    )
    s = {0: P(1)}
    for tensor in (s3, s4, s5):
        s.update({sum(1 << i for i in word): u for word, u in tensor.items()})
    m, f = bilinears(s)
    report("translation vector", [m[i] - sharp(q, q)[i] for i in ix])
    report(
        "eliminated dual translations",
        [m[i + 5] / 2 - contraction(v, B)[i] for i in ix],
    )
    report("eliminated real translation", [m[10] / 2 - sum(v[i] * R[i] for i in ix)])
    report("M2 holomorphic pullback", [f[i][j] - 2 * q[i, j] for i, j in pairs])
    raw = sum(v[i] * v[j] * f[i][j] for i in ix for j in ix) / 4
    expected = sum(v[i] * v[j] * q[i, j] for i, j in pairs)
    report("M2 CE three-bracket", [raw - expected])


def clifford():
    s3 = upper_form(q, 2)
    s4 = upper_form(col([2 * x for x in contraction(v, B)]), 1)
    s5 = {tuple(ix): -2 * sum(v[i] * R[i] for i in ix)}
    membrane(s3, s4, s5)
    w = [-2 * x for x in XqB]
    d0 = left_interior(col(R), s3)
    d1 = left_interior(B, s4)
    D = {ij: -d0[ij] - 2 * d1[ij] for ij in pairs}
    T = left_interior(B, s3)
    report("rotation w", [w[i] + 2 * T[i,] for i in ix])
    t3 = left_interior(B, s5)
    t4 = left_interior(col(R), s4)
    qcheck = lower_form({left: (2 * t3[left] - t4[left]) for left in s3}, 3)
    report(
        "q differential",
        [qcheck[ij] + 4 * sum(v[k] * D_H[k][ij] for k in ix) for ij in pairs],
    )
    dA = [
        [
            4 * sharp(q, D_H[j])[i] - 8 * sum(v[k] * D2_Y[k][j][i] for k in ix)
            for j in ix
        ]
        for i in ix
    ]
    answer = [
        [
            2 * w[k] * R[j] - 2 * sum(coeff(D, i, k) * coeff(B, j, i) for i in ix)
            for j in ix
        ]
        for k in ix
    ]
    report("A differential", [answer[i][j] - dA[i][j] for i in ix for j in ix])


def central():
    top = P(1)
    for b in B.values():
        top = top * b
    prism = P()
    for j, u in enumerate(q.values()):
        m = P((-1) ** j)
        for k, b in enumerate(B.values()):
            if j != k:
                m = m * b
        prism += u * m
    dR = [-4 * x for x in U]
    dq = {ij: -4 * sum(v[k] * D_H[k][ij] for k in ix) for ij in pairs}
    clr = prism.d(dR, dB0, dq)
    a = sum(v[i] * R[i] for i in ix) * top
    b = prism.d(zero, dB0, zero2)
    ratio("δ(q B^9) translation coefficient", [(clr - b, a)], -48)
    dv = [x / 2 for x in sharp(q, q)]
    report("square on the central primitive", [clr.d(dR, dB0, dq, dv)])
    target = (
        sum(1 << i for i in [0, *range(5, 15)]),
        tuple(20 + pairs.index(ij) for ij in [(1, 2), (3, 4)]),
    )
    test = b.d(dR, dB0, dq, dv)[target]
    if test != 48:
        raise AssertionError(("remaining central line", test))
    print("nonclosed central term coefficient", test)


if __name__ == "__main__":
    clifford()
    jets()
    jacobi()
    central()
