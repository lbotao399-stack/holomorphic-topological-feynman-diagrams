"""Finite endpoint tests, two relative invariants and the four-pair Ward term."""

from itertools import permutations, product
from math import factorial, prod
import json
import sympy as s

x, y, z = s.symbols("x y z")
w = x, y, z
a, b = s.symbols("a b")
basis = [x**i * y**j * z ** (3 - i - j) for i in range(4) for j in range(4 - i)]
perms = list(permutations(range(3)))


def sign(p):
    return (-1) ** sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])


def quartic(f):
    # Normalize the symmetric coefficient by f(w)=F(w,w,w).
    g = {t: s.diff(f, *(w[j] for j in t)) / 6 for t in product(range(3), repeat=3)}
    return s.factor(
        sum(
            prod(sign(c) for c in columns)
            * prod(
                g[tuple(columns[j][i - (i > j)] for j in range(4) if j != i)]
                for i in range(4)
            )
            for columns in product(perms, repeat=4)
        )
    )


def matrix_of(forms):
    return s.Matrix([[s.Poly(f, *w).coeff_monomial(m) for f in forms] for m in basis])


def sextic(f):
    C = s.hessian(f, w).adjugate()
    M = matrix_of([(C * s.hessian(t, w)).trace() for t in basis])
    return s.factor((M**3).trace())


def trace_coefficient():
    # Each leaf index carries exactly one exterior generator.
    X = [(0, 1), (0, 2), (0, 3), (1, 0)]
    Y = [(0, 1), (1, 0), (2, 0), (3, 0)]
    entries = X + Y
    terms = top = 0
    for left in permutations(range(4)):
        for right in permutations(range(4, 8)):
            for bits in product((0, 1), repeat=4):
                word = [
                    j
                    for i, q in enumerate(bits)
                    for j in ((right[i], left[i]) if q else (left[i], right[i]))
                ]
                pairs = [entries[j] for j in word]
                if all(pairs[t - 1][1] == pairs[t][0] for t in range(8)):
                    terms += 1
                    top += (-1) ** sum(bits) * sign(word)
    assert top == -32
    return dict(paths=terms, trace=top, paired=top * factorial(4))


def endpoint(k, N):
    # psi plus its even antifield dual, bar-psi plus its even dual.
    # Restore all endpoints from their two odd occupations and r.
    total = saturated = 0
    M = k * N
    for r in range(1, 2 * M + 1):
        for i, j in product(range(min(r, M) + 1), repeat=2):
            t = i + j - r
            if t <= 0:
                continue
            total += 1
            assert t <= min(r, M)
            for h in range(1, 4):
                if 3 * t >= 3 * (r + h - 1):
                    assert i == j == t == r and h == 1
                    saturated += 1
    return [k, N, total, saturated]


def main():
    fermat = x**3 + y**3 + z**3
    orbit = [t * s.diff(fermat, u) for t in w for u in w]
    H = a * fermat + 6 * b * x * y * z
    S, T = quartic(H), sextic(H)
    assert matrix_of(orbit).rank() == 9 and matrix_of(orbit + [x * y * z]).rank() == 10
    assert (
        S.subs(b, 0) == 0
        and S.subs({a: 0, b: 1}) != 0
        and T.subs({a: 1, b: 0}) == 6 * 72**3
    )
    f = sum(i * t for i, t in enumerate(basis, 1))
    charts = []
    for g in (
        s.eye(3),
        s.Matrix([[2, 1, 0], [0, 1, 3], [2, 0, -1]]),
        s.Matrix([[1, 1, 0], [2, 1, 3], [3, 1, 0]]),
        s.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]]),
    ):
        G = f.subs(dict(zip(w, g * s.Matrix(w))), simultaneous=True)
        u, v = quartic(G), sextic(G)
        assert (
            g.det() != 0
            and u == g.det() ** 4 * quartic(f)
            and v == g.det() ** 6 * sextic(f)
        )
        charts.append([str(g.det()), str(u), str(v)])
    print(
        json.dumps(
            dict(
                endpoints=[endpoint(k, N) for k in range(1, 5) for N in range(1, 9)],
                quartic=str(S),
                sextic=str(T),
                charts=charts,
                ghost=trace_coefficient(),
                dimensions=[
                    sum((r - 6 * j) % 4 == 0 for j in range(r // 6 + 1))
                    for r in range(25)
                ],
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
