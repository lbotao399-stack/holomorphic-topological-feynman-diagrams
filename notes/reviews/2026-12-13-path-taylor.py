"""Independent Fourier moments, derivative-of-determinant moments and sector margins."""

from itertools import combinations, product, permutations
from math import factorial, comb
from collections import Counter
from pathlib import Path
import json
import sympy as S
from flint import fmpq as Q, fmpq_mat as M


def gamma(j):
    # Gamma(j/2) with the factor sqrt(pi) suppressed for odd j
    if j % 2:
        return S.Rational(factorial(j - 1), 4 ** (j // 2) * factorial(j // 2))
    return S.Integer(factorial(j // 2 - 1))


def wedges():
    answers = []
    for r, s, c, d in [(1, 5, 3, 4), (3, 13, 5, 12), (2, 17, 8, 15)]:
        p = r * r
        q = s * s
        h = r * c
        g = r * d
        assert p * q - h * h == g * g
        for f, b in ((2, 5), (0, 1), (-3, 1), (-1, -2)):
            mu = S.Rational(q * f - h * b, s * g)
            nu = S.Rational(b, s)
            A = (nu - S.I * mu) / 2
            B = (nu + S.I * mu) / 2
            T = (c + S.I * d) / s
            a = S.Rational(q * f - h * b, g * g)
            e = S.Rational(p * b - h * f, g * g)
            val = []
            for j in range(15):
                coeff = 0
                const = 0
                for i in range(j + 1):
                    C = comb(j, i) * A**i * B ** (j - i)
                    k = 2 * i - j
                    if not k:
                        coeff += C
                    else:
                        const += C * (T**k - 1) / (S.I * k)
                row = [
                    S.expand_complex(y * gamma(j + 2) / (2 * g)) for y in (coeff, const)
                ]
                if j:
                    factor = S.Rational(j - 1, 2) * (a * f + e * b)
                    lo = [factor * x for x in (val[j - 2] if j > 1 else [0, 0])]
                    lo[1] += (
                        gamma(j)
                        * (a * b ** (j - 1) / s**j + e * f ** (j - 1) / r**j)
                        / 4
                    )
                    assert row == lo
                else:
                    assert row == [S.Rational(1, 2 * g), 0]
                val.append(row)
            answers.append(list(map(str, val[-1])))
    return answers


def diagrams():
    def rank(I):
        a = list(range(4))
        for t in I:
            i, j = [
                a[q]
                for q in dict(
                    x=(0, 3), y=(1, 3), z=(2, 3), s=(1, 2), v=(0, 1), t=(0, 2)
                )[t]
            ]
            a = [j if q == i else q for q in a]
        return len(I) - 4 + len(set(a))

    hist = [Counter() for _ in range(8)]
    for k in range(1, 6):
        for I in combinations("xyzsvt", k):

            def depth(c):
                return rank(set(I) - {c})

            x, y, z, s, v, t = (int(c in I) for c in "xyzsvt")
            Q = min(x, y, v)
            W = min(s, t, v)
            G = rank(I)
            a = min(x + W, t + v)
            b1 = min(v + min(t, z, x), t + x)
            R, T, Y, Z = map(depth, "styz")
            f = y + min(y + Y, s + b1) + min(y + Y, z + a)
            h = min(v + b1, x + a)
            d = t + s + z + y
            for j, (m, n) in enumerate(((R, Z), (R, T), (T, Z))):
                hist[2 * j][2 * (k + d) - 4 * G - 2 * Y - m - n] += 1
                hist[2 * j + 1][2 * (k + f + h) - 6 * G - 2 * Q - 4 * Y - m - n] += 1
            for j, (m, n) in enumerate(((v, Z), (min(x, v), T))):
                hist[6 + j][2 * (k + d + m) - 4 * G - 2 * Q - 3 * Y - n] += 1
    assert list(map(min, hist)) == [2, 1] * 3 + [2, 2]
    return [dict(sorted(t.items())) for t in hist]


def coupled():
    # Evaluate each term by differentiating a 4 by 4 determinant
    # on a mixed linear slide, in each of 36 orientations.
    rows = []
    for i in range(1, 7):
        x, y, z, s, v, t = i, 2 * i + 3, i * i + 1, 7, 5 * i - 1, 3 * i + 1
        q = x + y + v
        w = s + t + v

        def graph(a, b, c):
            return M([[a + b, -a, -b], [-a, a + c, -c], [-b, -c, b + c]])

        A = graph(z * w + s * t, y * w + s * v, x * w + t * v)
        B = graph(z * q + x * y, s * q + y * v, t * q + x * v)
        f = [
            [-s * v - s * y - v * y - v * z, -t * y + v * z],
            [-s * x + v * z, -t * v - t * x - v * x - v * z],
        ]
        f.append([-a - b for a, b in zip(*f)])
        F = M([r + [-sum(r)] for r in f])
        H = M([[-1, 1, 0]])
        G = M([[q, -v, -x], [-v, w, -t], [-x, -t, t + x + z]]).det()
        Z = w * q - v * v
        rho = Q(v * v, q * w)
        eta = v * G / Z
        n = 0

        def change(j, k):
            return M([[-int(a == j), int(a == k)] for a in range(3)])

        for j, k in product(permutations(range(3), 2), repeat=2):
            U, V = map(lambda p: change(*p), (j, k))
            P = U.transpose() * A * U
            R = V.transpose() * B * V
            for c in (Q(1, 4), Q(-2, 3), Q(7, 8)):

                def D(delta):
                    C = U.transpose() * (c * F + delta * H.transpose() * H) * V
                    return M(
                        [
                            a + b
                            for a, b in zip(
                                P.tolist() + C.transpose().tolist(),
                                C.tolist() + R.tolist(),
                            )
                        ]
                    ).det()

                initial = D(0)
                assert initial == G * G * q * w * (1 - c * c) * (1 - c * c * rho)
                response = eta * (D(1) - D(-1)) / (8 * initial)
                assert response == c * rho / (2 * (1 - c * c * rho))
                n += 1
        rows.append([str(G), str(rho), n])
    return rows


def moving():
    U, w, L, h = S.symbols("U w L h")
    p = U + w * L**2
    Q = (U + w) ** 2 + (L**2 - 1) * (1 + w**2)
    N = Q - p * h

    def deriv(f, b):
        return S.cancel(f.diff(U) + b * f.diff(h))

    assert deriv(N, -h / p) == Q.diff(U) and not deriv(N, (Q.diff(U) - h) / p)
    h1 = p / L**2
    h2 = (1 + w**2) / w
    R = S.cancel((N / h).subs(h, h2) / (N / h).subs(h, h1))
    assert S.cancel(R.subs(U, L**2 / w)) == 1
    num = S.cancel(R - 1).as_numer_denom()[0]
    assert not S.rem(num, Q, U)
    g = S.factor(S.cancel((R - 1) / Q))
    assert S.cancel(g-(U*w-L**2)/((L**2-1)*(L**2+U**2)*(w**2+1)))==0
    assert (
        S.cancel(
            R.diff(U) / R
            - (1 / (U + w) + w / (U * w - 1) + 1 / p - 2 * U / (U**2 + L**2))
        )
        == 0
    )
    # Derivative of log N, viewed as a 1-form in the new variable h.
    assert S.cancel(N.diff(U) / N / h - Q.diff(U) / (h * N) + 1 / N) == 0
    # Further contacts of the two forbidden roots with letters used in the primitive.
    factors = []
    for q in (-w, -w * L**2, 1 / w, S.I * L, -S.I * L):
        z = S.factor(Q.subs(U, q), extension=S.I)
        for t in S.fraction(z):
            for k, n in S.factor_list(t, extension=S.I)[1]:
                assert not S.rem(
                    (w**2 + 1) * (w**2 + L**2) * (1 + w**2 * L**2) * w * (L**2 - 1) * L,
                    k,
                    w if k.has(w) else L,
                )
        factors.append(str(z))
    return dict(contact=str(g), values=factors)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                wedges=wedges(), sectors=diagrams(), mixed=coupled(), crossed=moving()
            ),
            indent=1,
        )
    )
