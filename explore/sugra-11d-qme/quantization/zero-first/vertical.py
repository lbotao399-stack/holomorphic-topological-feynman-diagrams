"""Integer checks of the scalar exterior derivative bound."""

from math import comb


def family(s):
    return comb(s + 6, 5) - (s + 2)


def allowance(c):
    return sum(
        comb(h + 3, 3) * (c + 1 - 4 * h - 2 * z)
        for h in range(1, c // 4 + 1)
        for z in range((c - 4 * h) // 2 + 1)
    )


def polynomial():
    delta = []
    for r in range(17, 106):
        s = r - r // (15 if r < 43 else 14)
        c = 2 * s + 5
        gap = (
            3 * c * family(s) - (2 * c + 10) * (family(r) + 2) - 3 * (allowance(c) - 45)
        )
        assert gap > 0
        delta.append((gap, r))
    print("r=17 through 105: minimum strict margin and index", min(delta))
    assert allowance(171) - 45 == 95096691
    scale = 14**5
    gap = (513 * 13**5 - 352 * scale) * comb(112, 5)
    gap -= scale * (513 * 108 + 3 * 95096691)
    assert gap > 0
    print("r=106: margin after multiplying by 14^5", gap)
    assert family(16) == 26316
    assert 6 * 4384 + 10 <= family(16) < 6 * 4385 + 10


def orders():
    print("s, C, last order by the first bound, last order by the derivative bound")
    for s in range(5, 17):
        c = 12 if s == 5 else 2 * s + 5
        m = (c * family(s) + 45 - allowance(c) - 1) // (2 * c + 10)
        print(s, c, (family(s) - 10) // 6, (m - 4) // 2)


if __name__ == "__main__":
    polynomial()
    orders()
