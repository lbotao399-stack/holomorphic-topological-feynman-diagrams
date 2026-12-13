"""Check the classical differential on the eleven-wave sl8 and sl5 tests in actual matrices."""

from fractions import Fraction
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import fmpz_mat, fmpq_mat

DATA = Path(__file__).resolve().parents[2] / "explore/taxonomy/10d-order-three/ce/detector.json"


def matrix(n, i, j):
    a = fmpq_mat(n, n)
    a[i - 1, j - 1] = 1
    return a


def trace(a):
    return sum(a[i, i] for i in range(a.nrows()))


def oriented_traces(colours):
    out = 0
    for p in permutations(range(4)):
        a, b, c, d = (colours[j] for j in p)
        # Interchanging spectators interchanges momentum columns modulo
        # total conservation. The determinant occurs cubed.
        out += trace(a * b * c * d)
    return out


def run(n):
    data = json.loads(DATA.read_text())
    assert [row["index"] for row in data["graphs"]] == list(range(83))
    coeffs = tuple(sum(Fraction(row["value"][j]) for row in data["graphs"]) for j in range(2))
    assert coeffs == (Fraction(1, 4320), 0)
    assert sum(row["groups"] for row in data["graphs"]) == 2421
    identity = sum((matrix(n, i, i) for i in range(1, n + 1)), fmpq_mat(n, n))
    colours = [matrix(n, i, i) - identity / n for i in (1, 2, 3)] * 2
    if n == 8:
        colours.extend(matrix(n, i, j) for i, j in ((4, 5), (5, 6), (6, 7), (7, 8), (8, 4)))
    else:
        colours.extend([matrix(n, 4, 5), matrix(n, 5, 4)] + [matrix(n, 4, 4) - matrix(n, 5, 5)] * 3)
    assert not any(map(trace, colours))
    waves = (
        [(1, 0, 0, 0, 0)] * 3
        + [(0, 1, 0, 0, 0)] * 3
        + [(0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1), (0, 0, 1, 2, 3), (-3, -3, -2, -3, -4)]
    )
    assert not any(sum(column) for column in zip(*waves))
    answers = []
    for i, j in combinations(range(11), 2):
        pair = colours[i] * colours[j] - colours[j] * colours[i]
        if pair == fmpq_mat(n, n):
            continue
        assert i >= 6
        rest = [k for k in range(6, 11) if k not in (i, j)]
        tr = oriented_traces([pair, *(colours[k] for k in rest)])
        assert int(tr) % 4 == 0 and tr == int(tr)
        merged = tuple(a + b for a, b in zip(waves[i], waves[j]))
        momenta = [waves[0], waves[3], merged, *(waves[k] for k in rest[:2])]
        det = int(fmpz_mat(momenta).det())
        answers.append((-1) ** (i + j) * det**3 * int(tr) // 4)
    assert answers == ([1, 1, 1, -64, 1] if n == 8 else [12, -32, 32, 4, 4, -108, -32])
    value = coeffs[0] * sum(answers)
    assert value == Fraction(-1, 72 if n == 8 else 36)
    print(f"Eleven-wave sl{n} differential", answers, "times", coeffs[0], "=", value)


if __name__ == "__main__":
    run(8)
    run(5)
