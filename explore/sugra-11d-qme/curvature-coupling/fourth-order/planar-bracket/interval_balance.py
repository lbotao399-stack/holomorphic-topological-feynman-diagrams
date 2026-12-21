"""Reassemble the projected fourth Wilson interval from exact graph records."""

from fractions import Fraction as F
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 1536**2


def rows(name, prefix):
    return [
        line.split()
        for line in (ROOT / (name + ".log")).read_text().splitlines()
        if line.startswith(prefix)
    ]


def one(name, prefix):
    (row,) = rows(name, prefix)
    return row


def add(*values):
    return tuple(sum(column) for column in zip(*values, strict=True))


def opposite(value):
    return tuple(-v for v in value)


def wilson():
    # The two folded cycles include both the vertex and ordered-word corrections.
    nets = rows("interval_four", "net ")
    assert len(nets) == 3
    assert all(F(w[-3]) + F(w[-2]) == F(w[-1]) for w in nets)
    # The three-probe tree enters with opposite flag sign.
    assert [" ".join(w[1:4]) for w in nets] == ["(1, 3, 2)", "(2, 2, 2)", "(2, 2, 1)"]
    converted_two = tuple(
        sum(sign * F(row[k]) for sign, row in zip((1, 1, -1), nets, strict=True))
        for k in (-3, -2)
    )
    assert converted_two == tuple(map(F, one("interval_four", "conversion ")[1:3]))
    two = sum(converted_two) * SCALE
    assert two == F(one("interval_four", "conversion ")[-1])
    # Series-parallel graphs, then the grouped tetrahedral and other pairs.
    sp = [one("interval_sp", f"{j} raw ") for j in range(2)]
    assert all(F(w[4]) * SCALE == F(w[-1]) for w in sp)
    first = sum(F(w[-1]) for w in sp)
    assert first == F(one("interval_sp", "sum ")[-1])
    terms = [(first, F())]
    for name, count in (("k4", 6), ("pairs", 3), ("distinct", 19), ("collision", 6)):
        stem = "interval_" + name
        records = [w for w in rows(stem, "graph ") if w[1] != "tie"]
        assert len(records) == count
        values = add(
            *((F(w[-3] if w[-2] == "pi2" else w[-2]), F(w[-1])) for w in records)
        )
        assert values == tuple(map(F, one(stem, "eta4 ")[1:]))
        converted = tuple(v * SCALE for v in values)
        assert converted == tuple(map(F, one(stem, "s6V2 ")[1:]))
        terms.append(converted)
    pairs = add(*terms[:-1])
    triples = terms[-1]
    layers = []
    for j in (4, 22):
        parts = rows("interval_angles", f"graph {j} channel ")
        assert len(parts) == 2
        face = one("interval_angles", f"graph {j} boundary ")
        assert face[4:6] == ["1370", "shift"]
        value = add((F(face[6]), 0, 0), *(tuple(map(F, w[-3:])) for w in parts))
        (final,) = [w for w in rows("interval_angles", f"graph {j} ") if len(w) == 5]
        assert value == tuple(map(F, final[-3:]))
        layers.append(value)
    parallel = add(*layers)
    assert parallel == tuple(map(F, one("interval_angles", "total ")[1:]))
    table = {
        tuple(map(int, w[:2])): int(w[3])
        for w in rows("interval_four", "")
        if len(w) == 6 and all(s.isdecimal() for s in w)
    }
    assert [table[4, j] for j in range(2, 6)] == [44, 37, 13, 1]
    assert [table[3, j] for j in range(3, 5)] == [6, 1]
    print("two folded cycles", two)
    print("four cycles, 44 pairs", *pairs)
    print("three cycles, six triples", *triples)
    print("four cycles, two triples", *parallel)
    return add((two, 0, 0), (*pairs, 0), (*triples, 0), parallel)


def bulk():
    # Soft coefficient of the planar four-loop sum, divided by pi^2.
    data = one("soft_distinct", "34 classes ")
    a, b = map(F, data[2:4])
    q, j = map(F, one("projections", "soft 6 ")[2:])
    assert j == 156
    u = ((q - 384**2 * a) / j, -(384**2) * b / j)
    assert u == tuple(map(F, one("soft_distinct", "u6 ")[1:]))
    for i, (c, d) in enumerate(
        zip(
            (0, -10800356836760, -2515093388656, 15549369819295),
            (256, -24, -56, 15),
            strict=True,
        )
    ):
        row = tuple(map(F, one("soft_distinct", f"K6 {i} ")[2:]))
        assert row == (
            F(c, 4420023300188496000000) + F(32 * d, 9) * a,
            F(32 * d, 9) * b,
        )
    # Reconstruct the two lower powers of V as well.
    theta = F(one("reduced", "6 ")[-1])
    assert 6 * F(one("reduced", "5 ")[-1]) - 156 * theta == F(one("reduced", "6 ")[1])
    print("c6, d^6 and d^3 V", F(6**6, factorial(13)), theta)
    return (*u, 0)


def bounds():
    # Alternating arctangent series and 2 atanh(1/3).
    def atan(n, m):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(m))

    lo = (16 * atan(5, 24) - 4 * atan(239, 9)) ** 2
    hi = (16 * atan(5, 25) - 4 * atan(239, 10)) ** 2
    assert 9 < lo < hi < 10
    log_lo = sum(F(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(24))
    log_hi = log_lo + F(9, 4 * 49 * 3**49)
    # Bound the decreasing 1/x^3 tail by its left and right integrals.
    n = 2048
    z = sum(F(1, j**3) for j in range(1, n + 1))
    z_lo, z_hi = z + F(1, 2 * (n + 1) ** 2), z + F(1, 2 * n**2)
    return (lo, hi), (lo * log_lo - 7 * z_hi / 6, hi * log_hi - 7 * z_lo / 6)


def check_range(data, periods, lower):
    a, b, c = data
    p, r = periods
    vals = [10**10 * (a + b * x + c * y) for x in p for y in r]
    assert lower < min(vals) <= max(vals) < lower + 1


def main():
    if not __debug__:
        raise RuntimeError("replay requires assertions")
    known = wilson()
    y = F(one("quantum", "degree 13 sigma_3^4 t00 ")[-1])
    assert y == F(one("quantum", "degree 13 h^4 Weyl prediction ")[-1])
    line = (SCALE * y / factorial(13) ** 2, 0, 0)
    assert line[0] == F(1428253, 1825268867296875)
    total = bulk()
    correction = add(total, opposite(line))
    rest = add(correction, opposite(known))
    assert add(line, known, rest) == total
    print("coordinates in 1, pi^2, pi^2 log 2 - 7 zeta(3)/6")
    print("bulk", *total)
    print("symmetric line", *line)
    print("all intervals", *correction)
    print("directly integrated", *known)
    print("remaining 1 + 35 + 13 + 1 by subtraction", *rest)
    periods = bounds()
    for value, floor in zip(
        (total, line, correction, known, rest), (26, 7, 18, 25, -7), strict=True
    ):
        check_range(value, periods, floor)
    print(
        "strict lower integer bounds after multiplication by 10^10", 26, 7, 18, 25, -7
    )
    print(
        "strict upper integer bounds after multiplication by 10^10", 27, 8, 19, 26, -6
    )


if __name__ == "__main__":
    main()
