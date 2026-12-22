"""Unrestricted closed-current jets in the higher scalar quotient. See currents.md."""

from collections import Counter
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
profiles = run_path(str(here / "vector.py"))["profiles"]


def possible(s, r, q, fiber=False):
    qc = 2 * s + 4 * r
    for beta in range(14 - q if fiber else 0, q + 5):
        high = fiber or beta >= 2
        h = 1 if high else 3
        t = 5 - h - s - r
        for x in profiles(beta, q, high, (9,) * 5, qc, extra=None):
            _j, _k2, _k3, n, E, M, _W, _Z, y, V, _H, _d, _G, _z, _rows, a, _g = x
            if E - qc > 4 * M:
                continue
            if t > 0:
                boxes = (
                    sum(a[:t])
                    + min(n, h * t)
                    + min(y, t)
                    + V
                    + min(M * t, M + E - qc)
                    + s
                    + r * min(3, t)
                )
                width = a[t - 1] + M + min(n, h) + bool(y) + V + s + r
                if boxes < 9 * t or width < 9:
                    continue
            yield beta, x


def family_a():
    count = Counter()
    for qc in range(2, 11, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            if (s, r) == (2, 0):
                for q in (18, 19):
                    assert not list(possible(s, r, q, fiber=True))
                    print("A fiber at q", q, "two D, empty")
                continue
            for b, x in possible(s, r, 18):
                assert (s, r) == (1, 0)
                j, k2, k3, n, E, M, _W, _Z, y, V, H, _d, G, z, rows, a, g = x
                assert j == 0
                count[b] += 1
                if b == 0:
                    assert H == M == G == 0 and g == (0, 0) and E == 2
                    assert a in ((3, 3, 2, 2, 2), (4, 4, 2, 2, 2)) and V in (1, 2)
                    assert rows == (0, 1, 2, 3, 4) and z[4] == z[5]
                    print("A spin 0 k2,k3", k2, k3, "n,y,V", n, y, V, "alpha", a)
                else:
                    assert b == 1 and n <= 3
                    assert a[0] + bool(y) + M + V + 1 == 9 - n
    assert count == {0: 3, 1: 18}
    print("A one D", dict(count), "all other current types empty")


def family_b():
    check = run_path(str(here / "tail.py"))["check"]
    result = {}
    for j in range(3):
        for A in range(10, 19 + j):
            stat = check("BW", 0, j, A, 20 + j - A)
            if stat:
                result[j, A] = (stat["blocks"], stat["dim"], stat["rank"])
    assert result == {(0, 10): (11, 12, 12), (0, 11): (3, 3, 3)}
    print("B one D (j,A): (blocks,inputs,rank)", result)


if __name__ == "__main__":
    family_a()
    family_b()
