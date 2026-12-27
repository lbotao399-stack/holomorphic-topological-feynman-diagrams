"""Effective six-loop four-input term and its two-loop subtraction."""

from argparse import ArgumentParser
from itertools import combinations
from math import comb, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mat, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
LOWER = run_path(str(HERE / "projections.py"))
THETA = LOWER["THETA"]
B3 = LOWER["B3"]
FRAMES = LOWER["FRAMES"] + ((2, 5), (3, 5), (4, 5), (2, 6))


def heat(shape, frame, full):
    """One power thirteen or two distinct powers seven, with no coupling."""
    one = two = THETA["RING"].constant(0)
    for order in THETA["ORDERS"]:
        count = LOWER["multiplicity"](shape, order, full)
        if not count:
            continue
        d, areas = THETA["geometry"](shape, order, THETA["finite_waves"](*frame))
        if not d:
            continue
        base = count * d * THETA["sign"](order)
        powers = [a**6 for a in areas]
        single = sum(a * a for a in powers)
        pair = (sum(powers) ** 2 - single) // 2
        for a in sorted(areas, key=len):
            single *= a
            pair *= a
        one += base * single
        two += base * pair
        del single, pair
    return THETA["integral"](shape, one), THETA["integral"](shape, two)


def insertions(frame, full):
    a, b = (heat(shape, frame, full) for shape in THETA["SHAPES"])
    return [384 * (i - j) for i, j in zip(a, b, strict=True)]


def basis(x, y, z):
    t = (y, z, x, 0)
    delta = prod(i - j for i, j in combinations(t, 2))
    u, v, w = ((2 * (t[0] + t[i]) - sum(t)) ** 2 for i in range(1, 4))
    p = u + v + w
    q = u * u + v * v + w * w - u * v - v * w - w * u
    h = (3 * u - p) * (3 * v - p) * (3 * w - p)
    return [
        delta * a
        for a in (
            p**7,
            p**5 * q,
            p**4 * h,
            p**3 * q**2,
            p**2 * q * h,
            p * q**3,
            p * h**2,
            q**2 * h,
        )
    ]


def pi_bounds():
    def partial(a, n):
        return sum(fmpq((-1) ** j, (2 * j + 1) * a ** (2 * j + 1)) for j in range(n))

    return [16 * partial(5, i) - 4 * partial(239, j) for i, j in ((24, 9), (25, 10))]


def bounds(name, values, places, floor):
    low, high = sorted(z * 10**places for z in values)
    assert floor < low < high < floor + 1
    print("strict bounds", name, "times 10^", places, floor, floor + 1)


def four():
    entries = (HERE / "soft_distinct.log").read_text().splitlines()
    values = next(row.split()[1:] for row in entries if row.startswith("u6 "))
    a, b = map(THETA["fraction"], values)
    assert b and B3 == fmpq(-323, 675675)
    return [a + b * p**2 for p in pi_bounds()]


def rows(saved, full):
    data = {}
    if saved:
        for row in saved.read_text().splitlines():
            if row.startswith("theta "):
                _, i, j, a, b = row.split()
                assert (int(i), int(j)) not in data
                data[int(i), int(j)] = [THETA["fraction"](s) for s in (a, b)]
        assert tuple(data) == FRAMES
    result = []
    for i, j in FRAMES:
        frame = (i, j)
        values = data[frame] if saved else insertions(frame, full)
        print("theta", i, j, *values, flush=True)
        result.append(
            values + [LOWER["jacobi"](frame, *pair) for pair in ((1, 19), (7, 13))]
        )
    return result


def jacobi(x, y, z, i, j):
    out = sum(a**i * (b - c) ** j for a, b, c in ((x, y, z), (y, z, x), (z, x, y)))
    if i != j:
        out += sum(a**j * (b - c) ** i for a, b, c in ((x, y, z), (y, z, x), (z, x, y)))
    return out


def residual(row):
    """Coefficients of u6 and 1 after adding the unknown cubic Jacobi column."""
    a, b, _, d = row
    return -a - B3 * d, -(B3**2) * b


def replay(saved, full):
    u6 = four()
    table = rows(saved, full)
    evaluation = [basis(1, -i, -j) for i, j in FRAMES]
    matrix = fmpq_mat(evaluation[:8])
    assert matrix.det()
    coords = matrix.solve(fmpq_mat(table[:8]))
    assert fmpq_mat(evaluation) * coords == fmpq_mat(table)
    print("coordinates: theta13 theta77 J1,19 J7,13")
    for j, row in enumerate(coords.tolist()):
        print(j, *row)
    x, y, z = fmpz_mpoly_ctx.get(("x", "y", "z")).gens()
    polys = [v.to_dict() for v in basis(x, y, z)]
    for col, pair in enumerate([(1, 19), (7, 13)], 2):
        tree = jacobi(x, y, z, *pair).to_dict()
        for mono in set(tree).union(*polys):
            assert sum(
                int(g.get(mono, 0)) * coords[j, col] for j, g in enumerate(polys)
            ) == tree.get(mono, 0)

    def extract(mono):
        return [
            sum(int(g.get(mono, 0)) * coords[j, k] for j, g in enumerate(polys))
            for k in range(4)
        ]

    mono = (7, 11, 2)
    row = extract(mono)
    assert row[2:] == [0, 78]
    a, b = residual(row)
    print("x^7 y^11 z^2", *row)
    print("six plus marked four, u6 and constant", a, b)
    assert a == fmpq(11107308759873991601, 293677566869639452500)
    assert b == fmpq(-857465583833929325039, 35614859836406582127029070937500)
    bounds("six plus marked four", [a * u + b for u in u6], 13, 772)

    soft = [2 * 3**7 * coords[0, j] for j in range(4)]
    assert soft == [2 * r for r in extract((1, 17, 2))]
    assert soft[2:] == [342, 0]
    print("soft", *soft)
    a, b = residual(soft)
    print("soft plus 342 [V^3]c9, u6 and constant", a, b)
    bounds("soft plus cubic", [a * u + b for u in u6], 15, -108)

    assert [row[2] for row in table[:2]] == [1160164320, 542784342240]
    diff = [
        j / fmpq(table[1][2]) - i / fmpq(table[0][2])
        for i, j in zip(*table[:2], strict=True)
    ]
    assert diff[2] == 0
    a, b = residual(diff)
    print("frame difference, u6 and constant", a, b)
    bounds("frame difference", [a * u + b for u in u6], 17, 568)

    # Verify every interior coefficient selector through sixteen loops.
    for m in range(1, 9):
        for i in range(1, m // 2 + 1):
            j = m - i
            poly = jacobi(x, y, z, 6 * i + 1, 6 * j + 1).to_dict()
            for k in range(1, m):
                assert poly.get((6 * k + 1, 6 * (m - k) - 1, 2), 0) == (
                    comb(6 * (m - k) + 1, 2) if k in (i, j) else 0
                )
        poly = jacobi(x, y, z, 1, 6 * m + 1).to_dict()
        assert not any(
            poly.get((6 * k + 1, 6 * (m - k) - 1, 2), 0) for k in range(1, m)
        )
    values = [[-21 * B3**2, -78 * B3 * u, -21 * B3 * u, -78 * u**2] for u in u6]
    assert all(r * u == s * t for r, s, t, u in values)
    bounds("all six", [v[1] for v in values], 14, 9992)
    bounds("all eight", [v[3] for v in values], 18, -561)
    print(
        "four, six, eight determinant zero. Interior powers checked through sixteen loops."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--saved", type=Path)
    source.add_argument("--full", action="store_true")
    args = parser.parse_args()
    replay(args.saved, args.full)
