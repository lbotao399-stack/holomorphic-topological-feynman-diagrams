"""Four constant mixtures over Q, and their real obstruction by signed quartics."""

from itertools import permutations, combinations
from math import prod
from flint import fmpq as Q
import json

from one_square import g, m, chart, P, Matrix, new
from z5_general import Z, terms, projective, minors


# The five rows are unscaled after removal of the bare column.
def forms(i):
    d, S, f, h, fields = chart(i, [])
    Y = g.pencil(d)[0]
    A = [m.cofactor([Y[k] for k in T]) for T in combinations(S, 4)]

    def ev(p):
        return (
            sum(
                (Q(c) * P([0, 1]) ** int(e[0]) * h ** int(e[2]) for e, c in p.terms()),
                P([]),
            )
            % f
        )

    J = [[ev(p.derivative(j)) for p in A] for j in (0, 2)]
    return S, Y, f, A, J


def intervals(f):
    t = g.sp.Symbol("t")
    assert all(x.q == 1 for x in f)
    z = g.sp.Poly.from_list(list(reversed([int(x) for x in f])), gens=t)
    boxes = z.intervals(eps=g.sp.Rational(1, 10**100))
    D = 10**80
    out = []
    for (lo, hi), j in boxes[:2]:
        n = (D * Q(str(lo))).floor()
        a, b = Q(n, D), Q(n + 1, D)
        assert j == 1 and a <= Q(str(lo)) < Q(str(hi)) <= b and f(a) * f(b) < 0
        out.append((a, b))
    assert len(out) == 2 and out[0][1] < out[1][0]
    return out


def plus(A, B):
    return A[0] + B[0], A[1] + B[1]


def mul(A, B):
    C = [u * v for u in A for v in B]
    return min(C), max(C)


def evaluate(p, X):
    lo = hi = Q(0)
    for c in reversed(list(p)):
        lo, hi = plus((c, c), mul(X, (lo, hi)))
    return lo, hi


def cross(J):
    ans = []
    for j in range(5):
        a = b = Q(0)
        for I in permutations([k for k in range(5) if k != j]):
            parity = j + sum(x > y for t, x in enumerate(I) for y in I[t + 1 :])
            w = Q((-1) ** parity)
            M = (w, w)
            for r, k in enumerate(I):
                M = mul(M, J[r][k])
            a, b = plus((a, b), M)
        ans.append((a, b))
    return ans


def real(i, f, A, J):
    roots = intervals(f)
    jets = [[evaluate(z, X) for z in row] for X in roots for row in J]
    weights = cross(jets)

    def ev(r):
        x = y = Q(0)
        for w, p in zip(weights, A):
            q = p(*r)
            x, y = plus((x, y), mul(w, (q, q)))
        return 1 if x > 0 else -1 if y < 0 else 0

    tests = [[1, 1, 1], [-1, 1, 3] if i == 95 else [-3, -3, 1]]
    signs = [ev(r) for r in tests]
    assert signs[0] * signs[1] == -1
    return dict(
        roots=[[str(q) for q in X] for X in roots], directions=tests, signs=signs
    )


def rational(i, S, Y):
    p, y = {
        95: (11, [1, 0, 1, 2, 6]),
        144: (13, [1, 2, 9, 8, 2]),
        76: (17, [1, 0, 12, 11, 1]),
    }[i]
    rows = [
        g.primitive([x for t in zip(*(g.coords([v]) for v in Y[k])) for x in t])
        for k in S
    ]
    A = Z(minors(rows, 4, 4))
    H = Z(A.transpose().hnf().tolist()[:5]).transpose()
    B = H.inv() * A
    assert all(w.q == 1 for w in B.entries())
    c = (Matrix([y]) * H.inv()).entries()
    weights = [int(w) for w in (Matrix([y]) * B).entries()]
    assert len(weights) == 15
    K = g.primitive([(-1) ** j * c[4 - j] for j in range(5)])
    u = next(k for k, x in enumerate(K) if x)
    M = [
        [K[u] * int(j == t) - K[t] * int(j == u) for j in range(5)]
        for t in range(5)
        if t != u
    ]
    (det,) = minors((Z(M) * Z(rows)).tolist(), 4, 4)
    assert any(det) and Z([weights, det]).rank() == 1
    singular = []
    residues = []
    for r in projective(p):
        w = sum(a * prod(z**b for z, b in zip(r, t)) for a, t in zip(weights, terms(4)))
        residues.append(w % p)
        if w % p == 0:
            for j in range(3):
                derivative = sum(
                    a
                    * t[j]
                    * prod(x ** (n - (k == j)) for k, (x, n) in enumerate(zip(r, t)))
                    for a, t in zip(weights, terms(4))
                    if t[j]
                )
                assert not derivative % p
            assert w % (p * p)
            singular.append([r, w // p % p])
    assert len(residues) == p * p + p + 1
    return dict(
        prime=p,
        coefficients=y,
        quartic=weights,
        missing=K,
        pivot=u,
        points=len(residues),
        singular=singular,
        digest=m.digest(residues),
    )


def test(i):
    S, Y, f, A, J = forms(i)
    return dict(index=i, basis=S, rational=rational(i, S, Y), real=real(i, f, A, J))


if __name__ == "__main__":
    print(json.dumps([test(i) for i in new], indent=1))
