"""Dimensions at principal weight twenty in the relative positive complex."""

import sys
from pathlib import Path

weights = (
    Path(__file__).resolve().parents[2]
    / "curvature-coupling"
    / "third-order"
    / "uniqueness"
    / "weight25"
)
sys.path.insert(0, str(weights))
from rows import table
from stabilizer import refined


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    _, grouped = table(17, 20)
    dimensions = []
    for m in range(12):
        # b = -1 at the fixed-length diagonal and decreases with degree.
        # For b >= -2 the shear upper bound gives b <= 6.
        for j in range(3):
            for b in range(-2, 7):
                for n in range(m + 1):
                    for c in range(m - n + 1):
                        u = m - n - c
                        r = 4 + b + c - 2 * j
                        a = u + 3 * c - 12 - 3 * j + 3 * b
                        if not (0 <= a <= 6) or r < 0:
                            continue
                        assert m + 2 * r + u + c - (2 - j) + 6 - a == m + 4 - b + 20
                        assert 3 * (r - 2 + j) + u + 6 - a == 24
                        if not n:
                            assert r != 0
                        if j:
                            assert not (n == r == j == 1)
        chi = sum((-1) ** i * d for i, d in enumerate(grouped[str(m)]))
        low = [sum(dim for t, dim in refined(m, b, 4)) for b in range(7)]
        prod = chi - sum((-1) ** i * d for i, d in enumerate(low))
        for b in (-1, -2):
            for (n, u, c, a, r), d in refined(m, b, 4):
                assert u == 0 and a == 6 and r == 10
        diag = sum(d for t, d in refined(m, -1, 4))
        dimensions.append(prod + diag)
        print(
            "length",
            m,
            "Euler",
            chi,
            "below",
            *low,
            "product",
            prod,
            "puncture",
            diag,
            "Ward",
            prod + diag,
        )
    assert dimensions == [0] * 7 + [15, 371, 3815, 20880, 69374]


if __name__ == "__main__":
    main()
