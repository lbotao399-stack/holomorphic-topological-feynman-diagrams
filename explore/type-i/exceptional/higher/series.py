"""All seven primitive higher moments, computed independently from signed charge sums."""

import sys
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "heterotic"))
from moments import E4, E6, LAST, ONE, add, discriminant, mul, partitions, power, scale

DEGREES = (2, 8, 12, 14, 18, 20, 24, 30)
COORDINATES = (1, 2, 4, 8, 16, 32, 64, 128)
MAX = max(DEGREES) - 1
LIMIT = 8 * LAST


def pairs(axis, parity, twisted, marked):
    # d = twice a lattice coordinate. Combine +d and -d.
    for d in range(parity, isqrt(LIMIT) + 1, 2):
        factors = []
        for k in range(MAX + 1):
            moment = sum(
                (-1) ** (twisted * ((z // 2) % 2))
                * (z if marked else 1)
                * (z * axis) ** k
                for z in {d, -d}
            )
            if moment:
                factors.append(
                    (k, tuple((j, comb(j, k) * moment) for j in range(k, MAX + 1)))
                )
        if factors:
            yield d * d, factors


def moments(i, parity, twisted):
    # In row s store moments (d.x)^j weighted by the marked d_i.
    rows = {0: [1] + [0] * MAX}
    for l, axis in enumerate(COORDINATES):
        out = {}
        for cost, factors in pairs(axis, parity, twisted, i == l):
            for s, values in rows.items():
                if s + cost > LIMIT:
                    continue
                dest = out.setdefault(s + cost, [0] * (MAX + 1))
                for k, entries in factors:
                    for j, fn in entries:
                        if values[j - k]:
                            dest[j] += values[j - k] * fn
        rows = out
    return rows


def gradients():
    table = [[[0] * 8 for m in DEGREES] for _ in range(LAST + 1)]
    for i in range(8):
        for parity in range(2):
            a, b = (moments(i, parity, c) for c in range(2))
            for s in a.keys() | b.keys():
                va = a.get(s, (0,) * (MAX + 1))
                vb = b.get(s, (0,) * (MAX + 1))
                for j, m in enumerate(DEGREES):
                    value = va[m - 1] + vb[m - 1]
                    assert value % 2 == 0
                    if value:
                        assert s % 8 == 0
                        table[s // 8][j][i] += m * value // 2
    return table


def check():
    g = gradients()
    # Doubled coordinates multiply the entire row m by 2^m, both for
    # the reference and for the replacement. This scaling cancels.
    denominator = int(fmpz_mat(g[1]).det())
    assert denominator
    assert denominator % 1009 * pow(2, -sum(DEGREES), 1009) % 1009 == 261
    print("doubled-coordinate Jacobian, stripped mod 1009", 261)
    delta = discriminant()
    osc = partitions(24)
    base = (
        None,
        ONE,
        E4,
        E6,
        mul(E4, E6),
        power(E4, 3),
        power(E4, 4),
        mul(power(E4, 4), E6),
    )
    cusp = (
        None,
        None,
        None,
        None,
        None,
        delta,
        mul(E4, delta),
        mul(mul(E4, E6), delta),
    )
    for j, m in enumerate(DEGREES):
        row = []
        for g_shell in g:
            numerator = int(fmpz_mat(g[1][:j] + [g_shell[j]] + g[1][j + 1 :]).det())
            row.append(F(numerator, denominator))
        assert row[1] == 1
        if m == 2:
            assert row == [F(n * c, 240) for n, c in enumerate(E4)]
            continue
        single = mul(row, osc)
        leading = base[j]
        correction = single[2] - leading[1]
        if cusp[j] is not None:
            leading = add(leading, scale(correction, cusp[j]))
        else:
            assert not correction
        assert tuple(row) == mul(leading, delta)
        assert single == (0, *leading[:-1])
        pair = mul(E4, single)
        assert pair == (0, *mul(E4, leading)[:-1])
        print(
            "degree",
            m,
            "cusp shift",
            correction,
            "single q^0..q^3",
            *single[1:5],
            "pair q^1",
            pair[2],
        )
    print(
        "direct shell checks",
        len(DEGREES) * LAST,
        "positive shells through norm",
        2 * LAST,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
