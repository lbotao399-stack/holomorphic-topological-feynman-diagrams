"""Wilson coefficients and reversals on the real normal family at degree 15."""

import sys
from math import factorial
from pathlib import Path

from sympy import Rational as F
from sympy import symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
from marked_four import get, pair, read, report, t
from real_channels import sign


def interval(f, low, high, left):
    assert sign(f.subs(V, low)) == left
    assert sign(f.subs(V, high)) == -left
    print(low, high, left, -left)


V = symbols("V")


def main():
    u6 = pair(get("soft_distinct", "u6 "))
    u7 = pair(get("marked_four", "u7 "), 1)
    k7 = pair(get("marked_four", "soft K7 "), 2)
    proj = {}
    for row in read("line_six"):
        if row[0] != "coefficient" or row[1] not in ("13", "15"):
            continue
        n, i, j = map(int, row[1:4])
        assert 2 * i + 3 * j + 1 == n and j % 2 == 0
        z = F(row[4]) / factorial(n) ** 2
        assert z == F(row[5]) and z * 24**i * (-1536) ** (j // 2) == F(row[6])
        proj[n, j // 2] = F(row[6])
    bulk = {}
    for k, h in ((6, u6), (7, u7)):
        n = 2 * k + 1
        assert proj[n, 0] == F(6**k, factorial(n))
        linear = F(
            next(s[-1] for s in read("reduced") if s[0] == str(k) and len(s) == 3)
        )
        bulk[n] = proj[n, 0] + linear * V + h * V**2
    line = {n: sum(proj[n, j] * V**j for j in range(3)) for n in (13, 15)}
    wilson = {n: (bulk[n] - line[n]).expand() for n in (13, 15)}
    w = wilson[15].coeff(V, 2)
    assert w == u7 - F(3246181927, 25191752483475703125)
    assert wilson[15].coeff(V) == -F(2555923942591, 99602576238911996250)
    assert sign(10000 * w - 7024 * u7) == sign(7025 * u7 - 10000 * w) == 1
    report("Wilson", w)
    effective = (u7 - u6 / 20 - F(get("line7", "reduced constant")[-1])) * 455 / 589824
    assert k7 + F(3538944, 13) * effective == -9 * u6 / 2 - F(
        28162329006095474093, 24399310499786331068803593750
    )
    h2 = F(get("marked_interval", "converted ")[-1])
    sp = F(get("marked_interval_sp", "full ")[-1])
    rest = w - h2 - sp
    assert u7 - rest == F(get("line7", "line plus h=2 and SP ")[-1])
    assert rest - F(589824, 455) * effective == pair(
        [r for r in read("line7") if r[:2] == ["u7-free", "gap"]][-1]
    )
    report("effective pair", effective, 10**25)
    report("100 other intervals", rest)
    assert all(sign(z) == 1 and z.diff(t) != 0 for z in (w, effective, rest))
    for name, column, points in [
        ("bulk", bulk, [(4, 5), (108, 109)]),
        ("line", line, [(9, 10), (172, 173)]),
    ]:
        print(name)
        for j, (a, b) in enumerate(points):
            interval(column[15], a, b, (-1) ** j)
    print("Wilson 15")
    interval(wilson[15], F(843514837979, 10**10), F(843514837980, 10**10), -1)
    print("Wilson 13")
    interval(wilson[13], 304, 305, -1)
    for n in (13, 15):
        assert (
            wilson[n].subs(V, 0) == 0
            and sign(wilson[n].coeff(V)) == -1
            and sign(wilson[n].coeff(V, 2)) == 1
        )
    for name, pol, z in [("bulk", bulk[15], 109), ("Wilson", wilson[15], 100)]:
        test = pol.subs(V, z)
        before = test + k7 * z**2 / 210
        assert sign(before) == -1 and sign(test) == 1
        print(name, "V", z)
        report("omitted", before)
        report("complete", test)


if __name__ == "__main__":
    assert __debug__
    main()
