"""Check the collision detector and the all-rank determinant construction.

Run with SymPy and assertions. All matrices and coefficients are exact.
"""

from itertools import product
from math import comb
from random import Random

import sympy as sp


def W(a, b):
    # Coefficient of 4 pi / k
    return (a[0] * b[0] * a[1] * b[1] - a[0] * b[1] * a[1] * b[0]).trace()


def pauli():
    imag = sp.I
    basis = [
        sp.eye(2),
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -imag], [imag, 0]]),
        sp.diag(1, -1),
    ]
    data = sp.Matrix(4, 4, sp.symbols("z:16"))
    y = [
        sum((data[i, j] * x for j, x in enumerate(basis)), sp.zeros(2))
        for i in range(4)
    ]
    data[:, 0] = sp.diag(1, 1, -1, -1) * data[:, 0]
    w = W(y[:2], y[2:]).expand()
    assert len(sp.Add.make_args(w)) == 24
    assert (w + 4 * imag * data.det(method="berkowitz")).expand() == 0
    print("Pauli block: all 24 quartic monomials with signed first column")


def elementary(m, last):
    # det(1+u m), via a characteristic polynomial, independently of the lift.
    coeff = m.charpoly().all_coeffs()
    return [
        (-1) ** j * coeff[j] if j < len(coeff) else sp.S.Zero for j in range(last + 1)
    ]


def lift(a, b, t, psi, last):
    """Values of the actual odd word on one odd direction psi."""
    n = a[0].rows
    left, right = sp.zeros(n), sp.zeros(n)
    for i, p in product(range(2), repeat=2):
        left += t[i, p] * a[i] * b[p]
        right += t[i, p] * b[p] * a[i]
    left_powers, right_powers = [sp.eye(n)], [sp.eye(n)]
    for _ in range(last):
        left_powers.append(left_powers[-1] * left)
        right_powers.append(right_powers[-1] * right)
    e = elementary(right, last)
    # Moving the first B label past l-1 other B's, then contracting
    # epsilon in t, leaves R^(l-2) before the odd slot and L^(j-l) after.
    u = [sp.S.Zero, sp.S.Zero]
    for j in range(2, last + 1):
        u.append(
            sum(
                (
                    (a[0] * right_powers[h] * psi[1] - a[1] * right_powers[h] * psi[0])
                    * left_powers[j - 2 - h]
                ).trace()
                for h in range(j - 1)
            )
        )
    v = [sp.S.Zero]
    for m in range(1, last + 1):
        v.append(
            sum(
                (-1) ** (j - 1) * (v[m - j] * left_powers[j].trace() + e[m - j] * u[j])
                for j in range(1, m + 1)
            )
            / m
        )
    return v, elementary(left, last), e


def vary(a, b, t, last):
    psi = [b[0] * x * b[1] - b[1] * x * b[0] for x in a]
    return lift(a, b, t, psi, last)


def check():
    rng = Random(14461)
    count = 0

    def mat(n):
        return sp.Matrix(n, n, [rng.randrange(-3, 4) for _ in range(n * n)])

    for n in range(1, 8):
        for t in (
            sp.eye(2),
            sp.Matrix([[2, -1], [1, 1]]),
            sp.Matrix([[2, 1], [4, 2]]),
            mat(2),
        ):
            a, b = [mat(n), mat(n)], [mat(n), mat(n)]
            v, el, er = vary(a, b, t, n + 2)
            for j in range(2, n + 3):
                assert t.det() * v[j] == el[j] - er[j]
                if j > n:
                    assert v[j] == 0
                count += 1
    print("dense matrix variation and vanishing checks", count, "sizes 1..7")

    # Singular t tests exact polynomial division. At block size two and
    # arbitrary extra blocks, compare the odd variation itself to W.
    a, b = [mat(2), mat(2)], [mat(2), mat(2)]
    assert W(a, b) != 0
    for n in range(1, 7):
        spec = [[rng.randrange(1, 5) for _ in range(n - 1)] for _ in range(4)]
        block = [sp.diag(y, *s) for y, s in zip(a + b, spec, strict=True)]
        for t in (sp.Matrix([[1, 1], [1, 1]]), sp.Matrix([[1, 2], [4, 3]])):
            v, _, _ = vary(block[:2], block[2:], t, n + 1)
            q = [
                sum(
                    t[i, p] * spec[i][s] * spec[2 + p][s]
                    for i, p in product(range(2), repeat=2)
                )
                for s in range(n - 1)
            ]
            assert v[n + 1] == -W(a, b) * sp.prod(q) != 0

        hits = {
            tuple(s.count(i) for i in range(4)) for s in product(range(4), repeat=n - 1)
        }
        assert (
            len(hits)
            == comb(n + 2, 3)
            == sum((n - 2 * j) ** 2 for j in range((n + 1) // 2))
        )
        print("rank", n, "nonzero at rank", n + 1, "coefficient tests", len(hits))


def jacobian():
    # Reduce the odd trace word on a diagonal brane directly. Only psi^A
    # occurs. Convert to component derivatives F_A = (-coeff_psi2, coeff_psi1).
    # U_j gives -(j-1) A q^(j-2) in the marked A variation. Taking divergence
    # in A gives the extra j. Work in independent traces and pass to
    # spectator power sums only at the end.
    u, x = sp.symbols("u x")
    w = sp.symbols("w:8")
    for n in range(1, 8):
        # At the split, the global powers are held fixed in taking divergence.
        # Use integer nonconstant spectator values to keep the expansion small.
        all_q = [x, x, *range(2, n + 1)]
        e = sp.Poly(sp.prod(1 + u * s for s in all_q), u)
        v = [sp.S.Zero]
        for m in range(1, n + 2):
            v.append(
                sp.expand(
                    sum(
                        (-1) ** (j - 1)
                        * (
                            v[m - j] * sum(f**j for f in all_q)
                            - (
                                j * (j - 1) * x ** (j - 2) * e.nth(m - j)
                                if j > 1
                                else 0
                            )
                        )
                        for j in range(1, m + 1)
                    )
                    / m
                )
            )
        assert v[n + 1] == sp.factorial(n)
        direct = sum((-1) ** j * (j + 1) * x**j * e.nth(n - 1 - j) for j in range(n))
        assert sp.expand(direct - v[n + 1]) == 0
        # Equality before imposing any collision. Use independent e_j and
        # p_j from Newton's identity, so test as a symbolic polynomial.
        p = [0]
        d = [sp.S.Zero]
        elementary_values = [1, *w]
        for m in range(1, n + 2):
            p.append(
                (-1) ** (m - 1)
                * (
                    m * elementary_values[m]
                    - sum(
                        (-1) ** (j - 1) * elementary_values[m - j] * p[j]
                        for j in range(1, m)
                    )
                )
            )
            d.append(
                sp.expand(
                    sum(
                        (-1) ** (j - 1)
                        * (
                            d[m - j] * p[j]
                            - (
                                j * (j - 1) * x ** (j - 2) * elementary_values[m - j]
                                if j > 1
                                else 0
                            )
                        )
                        for j in range(1, m + 1)
                    )
                    / m
                )
            )
        assert (
            sp.expand(
                d[-1]
                - sum(
                    (-1) ** j * (j + 1) * x**j * elementary_values[n - 1 - j]
                    for j in range(n)
                )
            )
            == 0
        )
    print("Jacobian from odd words = radial divergence, formal degrees 0..6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    pauli()
    check()
    jacobian()
