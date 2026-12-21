"""Oriented mixed charge moments from signed half-integral lattice shells."""

import sys
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from moments import E4, LAST, ONE, discriminant, mul, partitions, shells


def orientation(r):
    # One derivative on each axis, with either spinor chirality.
    # Accumulate h_1 ... h_r on coordinates h_i=m_i/2 before taking a difference.
    values = {(0, 0): 1}
    for _ in range(r):
        out = Counter()
        for (norm, parity), count in values.items():
            end = isqrt(8 * LAST - norm)
            for j in range(-end, end + 1):
                if j % 2:
                    out[norm + j * j, parity ^ ((j // 2) % 2)] += count * j
        values = out
    assert all(not n % 8 for n, b in values)
    ans = []
    for k in range(LAST + 1):
        even, odd = (F(values[8 * k, b], 2**r) for b in (0, 1))
        assert even == -odd
        ans.append(even - odd)
    return tuple(ans)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    theta = shells((0,) * 8)
    neutral = tuple(theta[n, 0] for n in range(LAST + 1))
    assert neutral == E4
    osc = partitions(24)
    first, second = orientation(8), orientation(16)
    delta = discriminant()
    assert first == delta
    assert second == mul(delta, delta)
    e = mul(mul(first, neutral), osc)
    d = mul(second, osc)
    both = mul(mul(first, first), osc)
    assert e == (0, *E4[:-1])
    assert d == both == (0, *delta[:-1])
    assert mul(first, osc) == (0, *ONE[:-1])
    print("q^0 through q^%s" % (LAST - 1))
    print("one E8 chirality difference", *e[1:])
    print("both E8 differences or one D16+ difference", *d[1:])
    print("D16+ one chirality q^1 signed product", d[2] / 2)
