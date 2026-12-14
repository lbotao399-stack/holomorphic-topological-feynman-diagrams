"""Mixed cycle. Transverse traces, angular residues and a divisor calculation."""

from itertools import combinations, product
from fractions import Fraction
import json
import sympy as sy

axes = tuple(range(3))
subsets = [S for n in range(4) for S in combinations(axes, n)]


def eps(i, j, k):
    return int(sy.LeviCivita(i, j, k))


def trace():
    A, B, C, Q0, Q1 = sy.symbols("A B C Q0 Q1")

    def kernel(b, I):
        if b == 0 or 0 not in I:
            return
        S = I[1:]
        if len(S) == 1:
            yield b, S, C
            if S == (b,):
                for a in [1, 2]:
                    yield a, (a,), (B - C) / 2
        else:
            yield b, S, A

    def slot(a, X, b, Y):
        total = 0
        for I in subsets:
            for c, T, closed in kernel(a, I):
                if set(Y).intersection(T) or 0 not in Y + T:
                    continue
                j = sum(i > k for i in Y for k in T)
                U = tuple(sorted(Y + T))[1:]
                if set(X).intersection(U) or tuple(sorted(X + U)) != I:
                    continue
                j += sum(i > k for i in X for k in U)
                opened = Q0 if len(U) == 1 else Q1
                total += (-1) ** (j + len(I)) * closed * opened * eps(b, 0, c)
        return sy.expand(total)

    target = -2 * A * Q1 + (B + 3 * C) * Q0 / 2
    count = live = 0
    for a, b in product(axes, repeat=2):
        for X, Y in product(subsets, repeat=2):
            if len(X) + len(Y) != 2:
                continue
            result = slot(a, X, b, Y)
            assert (
                sy.expand(result - (eps(0, a, b) * target if X == Y == (0,) else 0))
                == 0
            )
            count += 1
            live += int(result != 0)
    x = sy.Symbol("x", positive=True)
    y = 1 - x
    uncut = target.subs(
        {
            A: sy.sqrt(x) / y**4,
            B: y**-4,
            C: (1 - 2 * y / 3) / y**4,
            Q0: (1 + x) / (6 * y**3),
            Q1: sy.sqrt(x) / (3 * y**3),
        }
    )
    assert sy.cancel(uncut * y**5) == sy.Rational(1, 6)
    return dict(tests=count, nonzero=live, scaled="1/6")


def residue():
    # Holomorphic quadratic Taylor tensor at the moving point.
    hit = nonzero = 0
    for a, j, b, m, n in product(axes, repeat=5):
        q = Fraction(0)
        for i in axes:
            pairs = ((i, j) == (m, n)) + ((j, i) == (m, n))
            q -= Fraction(eps(i, a, b) * pairs, 2 * 2 * 3 * 4)
        assert q == -Fraction(eps(m, a, b) * (j == n) + eps(n, a, b) * (j == m), 48)
        hit += 1
        nonzero += int(q != 0)
    return dict(tests=hit, nonzero=nonzero)


def primitive():
    p = sy.symbols("p0:3")
    k = sy.symbols("k0:3")
    f = sy.symbols("f0:3")

    def alt(a, v):
        return sum(eps(i, a, b) * v[i] * f[b] for i, b in product(axes, repeat=2))

    def d(l, x):
        return sy.expand(k[l] * x - p[l] * sum(b * sy.diff(x, b) for b in p))

    h = [alt(a, k) - 2 * alt(a, p) for a in axes]
    expressions = {}
    for l, a in product(axes, repeat=2):
        row = d(l, h[a]) + p[l] * h[a] - int(a == l) * sum(p[b] * h[b] for b in axes)
        flat = k[l] * alt(a, k)
        lin = (
            p[l] * alt(a, k)
            - 2 * k[l] * alt(a, p)
            - int(a == l) * sum(p[b] * alt(b, k) for b in axes)
        )
        assert sy.expand(row - flat - lin) == 0
        expressions[l, a] = lin
    for a in axes:
        assert sy.expand(sum(sy.diff(expressions[l, a], p[l]) for l in axes)) == 0
        # Leading singular term with the derivative and reference connection both normal.
        e = [expressions[l, a].subs(dict(zip(k, p))) for l in axes]
        for i, j in combinations(axes, 2):
            assert sy.expand(p[i] * e[j] - p[j] * e[i]) == 0
    z = sy.symbols("z0:3")
    F = (1 + z[0]) * (1 - z[0] + 2 * z[1]) / sy.sqrt(12)
    tests = []
    for l, b in product(axes, repeat=2):
        v = (
            sum(
                eps(i, a, b) * F.diff(z[a]) * F.diff(z[i], z[l])
                for i, a in product(axes, repeat=2)
            )
            / 24
        )
        tests.append(str(v.subs(dict.fromkeys(z, 0))))
    assert tests[2] == "-1/72"
    return dict(
        linear_terms=sum(
            len(sy.Add.make_args(sy.expand(q))) for q in expressions.values()
        ),
        physical=tests,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(trace=trace(), residue=residue(), primitive=primitive()), indent=2
        )
    )
