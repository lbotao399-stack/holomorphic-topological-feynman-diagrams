"""Exact mixed-ghost expansion for classical-defect.md. No symbolic packages."""

from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
import json
from math import comb, factorial as fac


def cross(a, b):
    """Pauli commutator after removing one factor of i."""
    return tuple(a[j - 2] * b[j - 1] - a[j - 1] * b[j - 2] for j in range(3))


def exterior(word):
    # epsilon, chi, xi, eta in that order
    if sorted(word) != list(range(4)):
        return 0
    return (-1) ** sum(x > y for x, y in combinations(word, 2))


def falling(i, j):
    if j > i:
        return 0
    return fac(i) // fac(i - j)


@cache
def moment(n, pos, k):
    """Last endpoint, one-based position. Direct beta integrals."""
    # position m depends only on last triangular pair
    if pos == n + 1:
        return F(fac(k + 1) * fac(n + 1), fac(n + k + 1))
    result = F(n * (n + 1), (n + k) * (n + k + 1))
    if pos > 1:
        result *= F(fac(pos) * fac(k + 1), fac(pos + k))
    for i in range(pos, n):
        result *= F(i * (i + 1), (i + k) * (i + k + 1))
    return result


e1, e2, e3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def mixed(n, d):
    length = n + d - 2
    m = n + 1
    count = 0
    total = [F(), F()]
    # A(P)B(t)H(Q)F(U) = (t-P)^length (Q-P)(t-U) times Omega.
    # Expand before any variation, with distinct ghost arguments.
    for i, h, f in product(range(length + 1), range(2), range(2)):
        scalar = (-1) ** (i + h + f) * comb(length, i)
        # (odd word, x power, y power, Pauli coordinates).
        ghost = [
            ((1,), f, 1, e3),
            ((2,), i + h, 0, e2 if n % 2 else e1),
            ((3,), 1 - h, n - 1, e3),
        ]
        # Remove i*g from the differential and i from the bracket.
        variations = [
            ((0,) + a + b, x + y, u + v, cross(t, s))
            for (a, x, u, t), (b, y, v, s) in combinations(ghost, 2)
        ]

        def jet(slot, dx):
            word, x, y, v = slot
            if x < dx or y != n - dx or not any(v):
                return None
            return (word, x - dx, v, falling(x, dx) * fac(y))

        for k in range(n + 1):
            spin = (-1) ** k * comb(n, k)
            for first, second in product(ghost + variations, repeat=2):
                l = jet(first, n - k)
                r = jet(second, k)
                if l is None or r is None:
                    continue
                a, u, t, p = l
                b, v, s, q = r
                # If the endpoints have no variation, try every spectator.
                if 0 in a + b:
                    trials = [(None, (), 0, None)]
                else:
                    trials = [
                        (j, (0,) + c, x, z)
                        for c, x, y, z in ghost
                        if not y
                        for j in range(m)
                    ]
                for j, c, x, z in trials:
                    sign = exterior(a + b + c)
                    if not sign:
                        continue
                    assert u + v + x + length - i + 1 - f == d
                    assert u * v == 0
                    for marked in range(m):
                        if j is not None and x and j != marked:
                            continue
                        # The other n! orders have identical scalar spectators.
                        w = s
                        for at in reversed(range(m)):
                            color = e1 if at == marked else e3
                            if j == at:
                                color = cross(z, color)
                            w = cross(color, w)
                        count += 1
                        trace = sum(a * b for a, b in zip(t, w))
                        weight = moment(n, m - marked, u) * moment(n, marked + 1, v)
                        total[int(2 in b)] += (
                            sign * scalar * trace * spin * p * q * weight
                        )
    # Fan mass divided by 2, multiplied by n! identical orders.
    # Divide out eta's (n-1)!. The stripped phase is i^(m+2).
    norm = F((-1) ** (n + 1 + (m + 2) // 2), 2 * fac(n) * fac(n + 1) * fac(n - 1))
    assert total[0] == total[1]
    measured = sum(total) * norm
    expected = F(n * fac(n + d - 1), fac(d) * fac(n) * fac(n + 1))
    expected *= sum((-1) ** k * comb(d, k) * moment(n, 1, k) for k in range(d + 1))
    assert expected > 0 and measured == (-1) ** (n + 1) * expected
    return measured, count


def weights(n, d):
    length = n + d - 2
    # Occupations of xi a, b, eta h, chi f in a distinguishing term.
    possible = []
    for a, b, h, f in product(range(2), repeat=4):
        if a + b == 0 or (a + b) % 2:
            continue
        # A and B share length pairs, each needed in full.
        # Their other pairs have occupations a+h and b+f.
        for ah, bf in product(range(4), repeat=2):
            if ah.bit_count() != a + h or bf.bit_count() != b + f:
                continue
            for j, k in product(range(1 + h * (n - 1)), range(1 + f)):
                possible.append(length + (ah >> 1) + (bf >> 1) - j - k)
    assert min(possible) == d
    return len(possible)


def main():
    matrix = []
    count = 0
    tests = 0
    for n in range(2, 10):
        row = []
        for d in range(9):
            v, t = mixed(n, d)
            count += t
            tests += weights(n, d)
            row.append(str(v))
        matrix.append(row)
    assert matrix[0][3] == "-21/50"
    print(
        json.dumps(
            {
                "fan_orders": [2, 9],
                "Taylor_orders": [0, 8],
                "orientation_and_color_terms": count,
                "possible_weights_tested": tests,
                "signed_response_in_units_of_g_cubed_tau_to_n_plus_one_over_32_pi_squared_to_n": matrix,
                "remaining_phase": "i on even rows n, 1 on odd rows n",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
