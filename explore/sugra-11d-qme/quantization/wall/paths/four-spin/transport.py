"""Bounds on passive four-spinor types with two through four vectors."""

from collections import Counter
from itertools import permutations
from math import comb
from pathlib import Path
from runpy import run_path

prior = run_path(str(Path(__file__).with_name("pairs.py")))
quadratic_weights = prior["quadratic_weights"]
profiles = prior["profiles"]
assert __debug__


def triple_types():
    layers = [Counter() for _ in range(4)]
    layers[0][(0,) * 5] = 1
    for a, m in quadratic_weights().items():
        for i in range(3, 0, -1):
            for j in range(1, min(i, m) + 1):
                for b, f in layers[i - j].items():
                    layers[i][tuple(y + j * x for x, y in zip(a, b))] += comb(m, j) * f
    w = layers[3]
    assert sum(w.values()) == comb(70, 3)
    out = Counter()
    for a in w:
        if a != tuple(sorted(a, reverse=True)):
            continue
        for s in permutations(range(5)):
            sign = (-1) ** sum(x > y for j, x in enumerate(s) for y in s[j + 1 :])
            out[a] += sign * w[tuple(x + s[i] - i for i, x in enumerate(a))]
    assert all(f >= 0 for f in out.values())
    assert len(+out) == 24 and sum(out.values()) == 33
    return sorted(+out)


def bounds(s, r, q, width, lower, fiber=None):
    """As in quadratic.bounds, but with separate upper and lower row tests."""
    qc = 2 * s + 4 * r
    for b in range(14 - q if fiber is not None else 0, q + 5):
        for h in (fiber,) if fiber is not None else range(4):
            if h >= 2 and b >= 2:
                continue
            t = 5 - h - s - r
            for x in profiles(b, q, h <= 1, (width,) * 5, qc, extra=None):
                _j, _k2, _k3, n, E, M, _W, _Z, y, V, _H, _d, _G, _z, _rows, a, _g = x
                if n > 5 * h:
                    continue
                u = n - int(fiber is None and b == 1 and h == 3)
                if u < 0 or E - qc > 4 * M:
                    continue
                for i in range(t):
                    size = i + 1
                    boxes = (
                        sum(a[:size])
                        + min(u, h * size)
                        + min(y, size)
                        + V
                        + min(M * size, M + E - qc)
                        + s
                        + r * min(3, size)
                    )
                    longest = a[i] + M + min(u, h) + bool(y) + V + s + r
                    if boxes < sum(lower[-t : 5 - t + size]) or longest < lower[-t + i]:
                        break
                else:
                    yield b, h, x


def test(h, lower):
    q = 18 - h
    width = 9 + h
    print("vectors", h, "q", q, "row minima", lower)
    if h == 2:
        for x in profiles(-1, 17, False, (width,) * 5, extra=None):
            _j, _k2, _k3, n, E, M, _W, _Z, y, V, _H, _d, _G, _z, _rows, a, _g = x
            assert sum(a[:2]) + M + E + min(6, n) + min(2, y) + V < sum(lower[3:])
        print("B empty")
    for qc in range(0, q - 7, 2):
        for r in range(qc // 4 + 1):
            s = qc // 2 - 2 * r
            if qc == 2 or h == 4 and qc == 0:
                assert not list(bounds(s, r, q, width, lower, 1))
                assert not list(bounds(s, r, q + 1, width, lower, 0))
                print("A current degree", qc, "all fibers and adjacent generic empty")
            else:
                cases = list(bounds(s, r, q, width, lower))
                if not cases:
                    continue
                assert h == 3 and qc == 0 and lower == (9, 9, 8, 7, 0)
                assert len(cases) == 2
                assert {x[2] for b, axes, x in cases} == {0, 1}
                for b, axes, x in cases:
                    j, k2, k3, n, E, M, _W, _Z, y, V, H, _d, _G, _z, rows, a, g = x
                    assert (b, axes, j, k2, n, E, M, y, V, H) == (
                        0,
                        3,
                        0,
                        1,
                        3 - k3,
                        0,
                        0,
                        5,
                        1,
                        0,
                    )
                    assert rows == (0, 1, 2, 3, 4) and g == (0, 0)
                    assert a == (2 + k3, 2 + k3, 2, 2, 2)
                    print("A no currents marked", k2, k3, n, a)
    print("A otherwise empty")


if __name__ == "__main__":
    extra = []
    for a in triple_types():
        rho = tuple(12 - x for x in reversed(a))
        if rho[2] >= 8 and rho[3] <= 6:
            extra.append(rho)
    assert extra == [(12, 9, 9, 6, 6)]
    print("triple quadratics: 24 types, 33 summands, six-row exceptions", extra)
    test(3, extra[0])
    for h in (2, 3, 4):
        test(h, (9,) * (5 - h) + (8, 7) + (0,) * (h - 2))
