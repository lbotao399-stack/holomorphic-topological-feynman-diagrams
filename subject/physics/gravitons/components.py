"""Component checks for LLC (8.8) and (9.8)-(9.14)."""

from fractions import Fraction
from itertools import permutations, product
from math import factorial

from sympy import I, eye, simplify, sqrt, trace, zeros


def odd(seq):
    if len(set(seq)) != len(seq):
        return 0
    return (-1) ** sum(i > j for k, i in enumerate(seq) for j in seq[k + 1 :])


def beta_action(order):
    # Odd slots 0:3 are theta. Slots 3:6 are beta. Apply the rightmost
    # functional derivative first with the theta prefactor on the left.
    word = [3, 4, 5]
    s = 1
    for j in reversed(order):
        pos = word.index(3 + j)
        s *= -((-1) ** pos)
        word.pop(pos)
        word.insert(0, j)
    return s * odd(word)


def kernels():
    # Compute the integral in the n=1,2 fan directly on its two cells.
    one = Fraction(1, 2)
    two = Fraction(1, 2) ** 2 * (Fraction(1, 2) - Fraction(1, 3))
    assert two == Fraction(1, 24)
    for n, value in enumerate((one, two), 1):
        assert value == Fraction(1, factorial(n) ** 3 * (n + 1))
    signs = [beta_action(order) for order in permutations(range(3))]
    assert signs == [-1] * 6
    # The ghost pair supplies (ig)^2. Omit g^2/(32 pi^2)^2.
    raw = I**3 * two / 2 * signs[0] * I**2
    physical = simplify(raw * 4 / (-I / sqrt(2)) ** 3)
    assert raw == -I / 48 and physical == -sqrt(2) / 6
    print("B80 B81 spoke signs", signs, "raw", raw, "physical", physical)
    # C contains -theta_2 theta_3 beta_1. A left derivative along theta_2
    # and another along theta_3 in either slot of the even product.
    beta_part = -odd([1, 2, 0])
    assert beta_part == -1
    factor = Fraction(1, 2 * beta_part)
    assert factor == Fraction(-1, 2)
    # The n=1 spoke factor survives only for matching gamma and beta labels.
    match = []
    for j in (0, 1):
        match.append(
            tuple(odd(w) for w in ((j + 1, (j + 2) % 3, 0), (0, j + 1, (j + 2) % 3)))
        )
    assert match == [(1, 1), (0, 0)]
    # Minus from (ig)^2 and minus on reversing the final two colour slots.
    unary = (-1) * I**2 * one / 2 * 2 * sum(match[0]) * I**2 * (-1)
    marked = I * one * I * (-2) * (-1) * (-1)
    assert unary == marked == 1
    print(
        "B86 B87 B89 matching",
        match,
        "extraction",
        factor,
        "unary",
        unary,
        "marked",
        marked,
    )
    table = {
        "gamma1": (1, 0, 0),
        "gamma2": (0, 1, 0),
        "beta1": (0, 1, 1),
        "dc": (0, 0, 0),
    }

    def degrees(*letters):
        return tuple(sum(table[j][i] for j in letters) for i in range(3))

    source = degrees("gamma1", "gamma1", "gamma2", "beta1")
    contact = degrees("dc", "gamma1", "gamma2")
    assert tuple(a - b for a, b in zip(source, contact, strict=True)) == (1, 1, 1)
    assert (sum(source), sum(contact)) == (5, 2)
    print("B91 degrees", source, contact)


def colours(N):
    # 2 tr(t_A t_B)=delta_AB. Use both real and imaginary off-diagonals.
    t = []
    for i in range(N):
        for j in range(i):
            e = eye(N)[:, i] * eye(N)[j, :]
            t.extend([(e + e.T) / 2, (e - e.T) / (2 * I)])
    for i in range(1, N):
        h = zeros(N)
        for j in range(i):
            h[j, j] = 1
        h[i, i] = -i
        t.append(h / sqrt(2 * i * (i + 1)))
    ind = range(len(t))
    assert all(2 * trace(t[i] * t[j]) == int(i == j) for i, j in product(ind, repeat=2))
    f = {
        (i, j, k): 2 * trace((t[i] * t[j] - t[j] * t[i]) * t[k]) / I
        for i, j, k in product(ind, repeat=3)
    }
    count = nonzero = 0
    for x, y, d, e in product(ind, repeat=4):
        # All undifferentiated ghosts. Each term is one varied colour slot.
        bare = sum(
            f[e, d, j] * f[j, x, y] + f[e, x, j] * f[d, j, y] + f[e, y, j] * f[d, x, j]
            for j in ind
        )
        assert bare == 0
        # Two differentiated ghosts. The spinor pairing is symmetric after
        # exchanging two odd fields and reversing the determinant.
        contact = sum(f[d, j, y] * f[j, e, x] + f[e, j, y] * f[j, d, x] for j in ind)
        unary = sum(f[x, j, d] * f[y, j, e] + f[x, j, e] * f[y, j, d] for j in ind)
        assert contact + unary == 0
        count += 1
        nonzero += int(unary != 0)
    assert nonzero
    print(
        "B90 SU",
        N,
        "bare and differentiated entries each",
        count,
        "nonzero unary",
        nonzero,
    )


if __name__ == "__main__":
    kernels()
    for N in (2, 3):
        colours(N)
