"""Four-loop contacts forced by the scalar QME on finite planar frames."""

from argparse import ArgumentParser
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
THETA = run_path(str(HERE / "reduced.py"))
SHAPES = THETA["SHAPES"]
FRAMES = ((1, 2), (2, 3), (1, 3), (2, 4), (3, 4), (1, 4))
B3 = fmpq(-323, 675675)
B4 = fmpq(-6200209, 45831035250)


def multiplicity(shape, order, full):
    if full:
        return 1
    a, b, c, d = order
    if shape == (1, 3, 3):
        # Exchange the long paths and reverse the whole theta.
        return 4 if a == 0 else 0
    # Exchange the short paths and reverse the long one.
    assert shape == (2, 2, 3)
    return 4 if a < b and c < d else 0


def insertions(shape, frame, full):
    """Integrals of the three two-loop insertions needed at orders 6 and 7."""
    waves = THETA["finite_waves"](*frame)
    ring = THETA["RING"]
    total = [ring.constant(0) for _ in range(3)]
    for order in THETA["ORDERS"]:
        factor = multiplicity(shape, order, full)
        if not factor:
            continue
        d, areas = THETA["geometry"](shape, order, waves)
        if not d:
            continue
        base = THETA["sign"](order) * d * factor
        squares = [a * a for a in areas]
        sixth = [a**3 for a in squares]
        single = sum(sixth)
        eighth = sum(a * b for a, b in zip(squares, sixth, strict=True))
        for i, multiplier in enumerate(
            (single, eighth, single * sum(squares) - eighth)
        ):
            # Multiply by the sparse area factors first to avoid dense convolution.
            term = base * multiplier
            for factor in sorted(areas, key=len):
                term *= factor
            total[i] += term
    return [THETA["integral"](shape, term) for term in total]


def jacobi(frame, i, j):
    r, s = frame
    triple = (1, -r, -s)
    value = 0
    for _ in range(3):
        x, y, z = triple
        value += x**i * (y - z) ** j
        if i != j:
            value += x**j * (y - z) ** i
        triple = y, z, x
    return value


def basis(frame, weight):
    r, s = frame
    t = (-r, -s, 1, 0)
    delta = prod(i - j for i, j in combinations(t, 2))
    u, v, w = ((2 * (t[0] + t[i]) - sum(t)) ** 2 for i in range(1, 4))
    p = u + v + w
    q = u * u + v * v + w * w - u * v - v * w - w * u
    h = (3 * u - p) * (3 * v - p) * (3 * w - p)
    if weight == 6:
        return [delta * x for x in (p**4, p**2 * q, p * h, q * q)]
    assert weight == 7
    return [delta * x for x in (p**5, p**3 * q, p * p * h, p * q * q, q * h)]


def replay(full):
    cols = [[], []]
    for frame in FRAMES:
        a, b = (insertions(shape, frame, full) for shape in SHAPES)
        x, y, z = (384 * (i - j) for i, j in zip(a, b, strict=True))
        v6 = -(B3 * B3 * jacobi(frame, 7, 7) + B3 * x)
        v7 = -(B3 * B4 * jacobi(frame, 7, 9) + B4 * y + B3 * z)
        cols[0].append(v6)
        cols[1].append(v7)
        print("theta", frame, x, y, z, flush=True)
        print("QME", frame, v6, v7, flush=True)
    for k, values in enumerate(cols, start=6):
        size = k - 2
        basis_matrix = fmpz_mat([basis(frame, k) for frame in FRAMES])
        minor = fmpz_mat([basis(frame, k) for frame in FRAMES[:size]]).det()
        assert minor
        print("basis determinant", k, minor)
        targets = [
            [v, jacobi(frame, 1, 2 * k + 1)]
            for frame, v in zip(FRAMES, values, strict=True)
        ]
        if k == 7:
            for frame, row in zip(FRAMES, targets, strict=True):
                row.append(jacobi(frame, 3, 13))
        result = fmpq_mat([basis(frame, k) for frame in FRAMES[:size]]).solve(
            fmpq_mat(targets[:size])
        )
        assert fmpq_mat(basis_matrix) * result == fmpq_mat(targets)
        print("QME, J1, (J3)", k)
        for i in range(size):
            print(*(result[i, j] for j in range(k - 4)))
        soft = [2 * 3**size * result[0, j] for j in range(k - 4)]
        assert soft[1:] == ([156] if k == 6 else [210, -6])
        print("soft", k, *soft)
        left = fmpq_mat([row[1:] for row in targets[: k - 5]]).inv() * fmpq_mat(
            [[row[0]] for row in targets[: k - 5]]
        )
        for frame, row in zip(FRAMES[k - 5 : size], targets[k - 5 : size], strict=True):
            diff = row[0] - sum(value * left[j, 0] for j, value in enumerate(row[1:]))
            assert diff
            print("projected", k, frame, diff)
    x = cols[0][1] / jacobi(FRAMES[1], 1, 13) - cols[0][0] / jacobi(FRAMES[0], 1, 13)
    assert x == fmpq(-2531990130086, 30848750727077292384375)
    print("integrated ratio difference", x)

    def marked(row):
        return row[2] - fmpq(2647, 25) * row[0] + fmpq(67, 300) * row[1]

    for indices in [(1, 15), (3, 13)]:
        assert not marked([jacobi(f, *indices) for f in FRAMES])
    y = marked(cols[1])
    assert y == fmpq(1068242295818819426503958, 62562334614836746330265625)
    print("integrated marked difference", y)

    def linked(unmarked, marked):
        return (
            marked[1] - fmpq(31464, 217) * marked[0] - fmpq(432000, 2821) * unmarked[0]
        )

    direction = [jacobi(f, 1, 13) for f in FRAMES]
    assert not linked(direction, [jacobi(f, 3, 13) for f in FRAMES])
    assert not linked([0], [jacobi(f, 1, 15) for f in FRAMES])
    z = linked(*cols)
    assert z == fmpq(753742113645118477413188552, 16472245621855749730450070625)
    print("linked difference", z)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--full", action="store_true")
    replay(parser.parse_args().full)
