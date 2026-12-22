"""Scalar higher-family bounds at determinant nine. See derivative.md."""

from pathlib import Path
from runpy import run_path

profiles = run_path(str(Path(__file__).with_name("vector.py")))["profiles"]
rectangle = (9,) * 5


def cases(extra):
    for qc in range(2 if extra else 0, 19, 2):
        for beta in range(-3, 23):
            for source in profiles(
                beta, 19 if beta < 0 else 18, beta >= 2, rectangle, qc, extra
            ):
                yield qc, beta, source


if __name__ == "__main__":
    for extra in range(3):
        raw = list(cases(extra))
        print("extra derivatives", extra, "raw", len(raw))
        for qc, b, x in raw:
            j, k2, k3, n, E, M, W, Z, y, V, H, d, G, z, rows, a, g = x
            print(
                " q_c",
                qc,
                "beta",
                b,
                "j,k2,k3",
                j,
                k2,
                k3,
                "n,y,V",
                n,
                y,
                V,
                "alpha",
                a,
            )
            if extra == 0:
                assert qc == 0 and E == 0 and j == 0
                if b == -1:
                    assert n == 0 and a == (6, 6, 2, 2, 2) and V == 4 and y == 5
                else:
                    assert b == 1 and V == 0 and y == 4 and n in (3, 4)
                    assert a[1] <= 4 or (a[1] == 5 and n == 3)
            elif extra == 2:
                assert (qc, b) == (2, -1)
                assert x == (
                    0,
                    1,
                    1,
                    2,
                    2,
                    0,
                    0,
                    0,
                    5,
                    2,
                    0,
                    2,
                    0,
                    (2, 2, 0, 0, 0, 0, 0),
                    (0, 1, 2, 3, 4),
                    (4, 4, 2, 2, 2),
                    (0, 0),
                )
            else:
                raise AssertionError(x)
