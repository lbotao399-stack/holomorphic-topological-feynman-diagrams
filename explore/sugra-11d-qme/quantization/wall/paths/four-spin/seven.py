"""The cone bounds from five vectors onward. See seven.md."""

from pathlib import Path
from runpy import run_path

data = run_path(str(Path(__file__).with_name("transport.py")))
bounds = data["bounds"]
profiles = data["profiles"]
assert __debug__


def test(h, lower):
    q = 18 - h
    N = 9 + h
    print("vectors", h, "q", q, "row minima", lower)
    for qc in range(0, q - 7, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            if h == 5 and qc == 0:
                assert not list(bounds(s, r, q, N, lower, 1))
                assert not list(bounds(s, r, q + 1, N, lower, 0))
                print("A no currents: all fibers and adjacent generic empty")
                continue
            terms = list(bounds(s, r, q, N, lower))
            if not (h == 7 and qc == 0):
                assert not terms
                continue
            assert len(terms) == 3 and [b for b, axes, x in terms] == [3, 4, 5]
            for b, axes, x in terms:
                j, k2, k3, n, E, M, _W, _Z, y, V, _H, _d, _G, _z, _rows, a, _g = x
                assert axes == 1 and j == n == E == M == V == 0 and a[0] + bool(y) <= 3
                print(
                    "A single active axis, b", b, "chains", k2, k3, "y", y, "alpha", a
                )
            assert not list(profiles(4, 11, True, (16,) * 5, extra=None, shift=2))
            print("A b=4 nonpure spin at most one")
    print("A otherwise empty")


if __name__ == "__main__":
    test(5, (8, 7, 5, 0, 0))
    test(6, (5, 5, 0, 0, 0))
    test(7, (5, 0, 0, 0, 0))
