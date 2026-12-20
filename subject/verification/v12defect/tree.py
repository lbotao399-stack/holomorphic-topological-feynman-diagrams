"""CP Figure 6. Euclidean ASD two-forms and the spin trace in (10.0.1)."""

from fractions import Fraction
from itertools import permutations, product


def sign(t):
    if len(set(t)) < len(t):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1 :])


def asd(i, mu, nu):
    return sign((i, mu, nu, 3)) - (i == mu and nu == 3) + (i == nu and mu == 3)


def exterior():
    for i, j in product(range(3), repeat=2):
        wedge = Fraction(
            sum(
                sign((mu, nu, r, s)) * asd(i, mu, nu) * asd(j, r, s)
                for mu, nu, r, s in permutations(range(4))
            ),
            4,
        )
        assert wedge == -2 * (i == j)
        if i == j == 0:
            norm = wedge
        for r, s in product(range(4), repeat=2):
            # DD* has symmetric momentum indices r,s.
            sym = sum(
                asd(i, r, mu) * asd(j, s, mu) + asd(i, s, mu) * asd(j, r, mu)
                for mu in range(4)
            )
            assert sym == 2 * (i == j and r == s)
    print("30  ASD wedge = -2 delta. DD* = -Delta identity.")
    return norm


def spin_trace():
    # Entries are (integer magnitude with sign, exponent of i).
    zero, one, imag = (0, 0), (1, 0), (1, 1)
    tau = (
        ((zero, imag), (imag, zero)),
        ((zero, one), ((-1, 0), zero)),
        ((imag, zero), (zero, (-1, 1))),
    )
    for n in (2, 3):
        for indices in product(range(3), repeat=n):
            trace = [0, 0]
            for row in product(range(2), repeat=n):
                value, exponent = 1, 0
                for m, i in enumerate(indices):
                    a, k = tau[i][row[m]][row[(m + 1) % n]]
                    value *= a
                    exponent += k
                trace[exponent % 2] += (-1) ** (exponent // 2) * value
            if n == 2:
                assert trace == [-2 * (indices[0] == indices[1]), 0]
            else:
                assert trace == [2 * sign(indices), 0]
                if indices == (0, 1, 2):
                    normalization = trace[0]
    print("30  tr(i sigma_i i sigma_j i sigma_k) = 2 epsilon_ijk.")
    return normalization


def vertex():
    for i, j, k in product(range(3), repeat=3):
        for r, s in product(range(4), repeat=2):
            value = Fraction(
                sum(
                    asd(k, mu, nu)
                    * (asd(i, r, mu) * asd(j, s, nu) + asd(i, s, mu) * asd(j, r, nu))
                    for mu, nu in product(range(4), repeat=2)
                ),
                2,
            )
            assert value == sign((i, j, k)) * (r == s)
            if (i, j, k, r, s) == (0, 1, 2, 3, 3):
                normalization = value
    print("30  All 432 symmetric line contractions = epsilon_ijk delta_rs.")
    return normalization


def coefficient():
    # Flux of -d(r^-2)/dr across S^3, with pi^2 stripped.
    flux = 2 * 2
    contractions = Fraction(2, 2)
    c = (2 * exterior()) ** 2 * vertex() * contractions / (flux * spin_trace())
    assert c == 2
    print(f"30  C times I pi^2 = {c} for tr(B wedge B), f lowered by tr, exp(-S).")
    print(
        f"30  Half insertions give {c / 4}. Lowering f by the action trace divides by I."
    )


if __name__ == "__main__":
    coefficient()
