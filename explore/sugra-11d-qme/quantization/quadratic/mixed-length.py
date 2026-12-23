"""Check the bracket tests and the length bounds for the three inputs."""

from collections import Counter
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
br = run_path(str(here / "../../curvature-coupling/fourth-order/pencils/mixed.py"))[
    "br"
]
data = run_path(str(here / "mixed-translations.py"))


def planar(p, r):
    return ("H", p, r - 1) if r else ("V", p - 2, 0)


def bracket_tests():
    steps = 0
    for h in range(2, 15):
        for p in range(h + 2):
            C = planar(p, h + 1 - p)
            factor, result = br(C, ("T", 1, 0))
            if p >= 2:
                assert not factor
            else:
                assert not factor or result == ("T", h, 1 - p)
            steps += 1
        for ell in range(26):
            factor, result = br(("H", 2, h - 2), ("T", 1, ell + 1))
            assert factor and result == ("T", h, ell)
            steps += 1
        for p in range(h + 3):
            if p >= 2:
                A, C = planar(3, 0), planar(p - 2, h + 3 - p)
            else:
                A, C = planar(0, 3), planar(p + 1, h - p)
            factor, result = br(A, C)
            assert factor and result == planar(p, h + 2 - p)
            steps += 1
    print("rational bracket tests", steps)


def h_degree(a, b, c):
    del c
    assert (a - b) % 2 == 0
    return 1 + (a - b) // 2


def intervals(T, forms, hess, generators):
    # Count three, two translation residues already extracted.
    E = 4 * T + 9 + 10
    e = 4 * T + 3 + 6
    out = Counter()
    for (a, b, c), v in hess.items():
        for u in range(1, (E + 3 - a - 4) // 6 + 1):
            for r in range(1, (E + 3 - a - 6 * u) // 4 + 1):
                for (x, y, z), w in generators.items():
                    h = h_degree(x, y, z)
                    assert h >= 0
                    out[u, h] += (
                        v
                        * w
                        * forms[
                            E - a - 6 * u - 4 * r - x,
                            e - b - 2 * u - 2 * r - y,
                            -c - 3 * r - z,
                        ]
                    )
    assert all(value >= 0 for value in out.values())
    edges = [sum(v for (u, h), v in out.items() if h + u == j) for j in range(1, 5)]
    print(
        "input",
        T,
        "lengths -5 through -2",
        *edges,
        "higher",
        sum(out.values()) - sum(edges),
    )
    assert max(h for u, h in +out) <= 13
    return sum(out.values())


if __name__ == "__main__":
    bracket_tests()
    F, G, H = data["forms"](64), data["gauges"](64)[1], data["hessian"](64)
    for line in (here / "mixed-translations.log").read_text().splitlines():
        t, k, d, total = map(int, line.split()[:4])
        if k == 3:
            assert intervals(t, F, H, G) == total
