"""Sum the marked cubic soft coefficient over the 34 classes and solve for u_7.

Reads the receipts soft_sp_marked.log, soft_k4_marked.log and soft_marked.log.
The unmarked lines of soft_marked.log are compared with the stored class
receipts, and the stored unmarked subtotals are reassembled from their logs.
"""

import re
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

here = Path(__file__).resolve().parent
NUM = r"(?<![\w/-])-?\d+(?:/\d+)?(?![\w/])"


def lines(name):
    return (here / name).read_text().splitlines()


def pair(text):
    a, b = re.findall(NUM, text.split(" sign ")[0])[-2:]
    return F(a), F(b)


def grab(name, pattern):
    hits = [line for line in lines(name) if re.match(pattern, line)]
    assert len(hits) == 1, (name, pattern, hits)
    return hits[0]


def stored():
    """Unmarked class receipts and the stored 34-class total."""
    out = {}
    for line in lines("soft_prism.log"):
        m = re.match(r"^(\d+) \d+ \d+ \d+ (" + NUM + r") (" + NUM + r")$", line)
        if m:
            out[int(m[1])] = (F(m[2]), F(m[3]))
    double = {}
    for line in lines("soft_double.log"):
        m = re.match(r"^off-edge (\d+) aut", line)
        if m:
            double[int(m[1])] = pair(line)
    paired = {}
    for line in lines("soft_pairs.log"):
        m = re.match(r"^graph (\d+) aut", line)
        if m:
            paired[int(m[1])] = pair(line)
    for c, g in [(16, 32), (18, 35), (30, 42)]:
        a, b = paired.pop(g)
        x, y = double.pop(c)
        out[c] = (a + x, b + y)
    assert not paired
    out.update(double)
    out[33] = pair(grab("soft_common.log", r"^class 33 "))
    for line in lines("soft_distinct.log"):
        m = re.match(r"^class (\d+) (" + NUM + r") (" + NUM + r") sign", line)
        if m:
            out[int(m[1])] = (F(m[2]), F(m[3]))
    assert sorted(out) == list(range(10, 34)), sorted(out)
    sp = F(re.findall(NUM, grab("soft_sp.log", r"^sum in units of pi squared"))[-1])
    k4 = pair(grab("soft_k4.log", r"^sum pi2"))
    total = pair(grab("soft_distinct.log", r"^34 classes"))
    a = sp + k4[0] + sum(v[0] for v in out.values())
    b = k4[1] + sum(v[1] for v in out.values())
    assert (a, b) == total
    return out, total


def computed():
    """Per-class sums of the part values in soft_marked.log."""
    parts = {"marked": defaultdict(dict), "unmarked": defaultdict(dict)}
    for line in lines("soft_marked.log"):
        m = re.match(r"^(marked|unmarked) value (\d+)([abc]) (" + NUM + r") (" + NUM + r")$", line)
        if m:
            parts[m[1]][int(m[2])][m[3]] = (F(m[4]), F(m[5]))
    return {
        kind: {c: tuple(sum(v[k] for v in d.values()) for k in range(2)) for c, d in by.items()}
        for kind, by in parts.items()
    }


def bounds(n):
    """Lower and upper rational bounds for pi from Machin's formula."""

    def arctan(x, k):
        return sum(F((-1) ** j, 2 * j + 1) * x ** (2 * j + 1) for j in range(k))

    lo = 16 * arctan(F(1, 5), 2 * n) - 4 * arctan(F(1, 239), 2 * n - 1)
    hi = 16 * arctan(F(1, 5), 2 * n - 1) - 4 * arctan(F(1, 239), 2 * n)
    assert lo < hi
    return lo, hi


def sign(r0, r1):
    """Sign of r0 + r1 pi^2."""
    for n in range(2, 60):
        lo, hi = bounds(n)
        ends = [r0 + r1 * p * p for p in (lo, hi)]
        if all(e > 0 for e in ends):
            return 1, n
        if all(e < 0 for e in ends):
            return -1, n
    raise AssertionError


def main():
    ref, (A, B) = stored()
    got = computed()
    seen = 0
    for c, v in sorted(got["unmarked"].items()):
        assert v == ref[c], (c, v, ref[c])
        seen += 1
    print("unmarked classes reproduced", seen)
    marked = got["marked"]
    missing = sorted(set(range(10, 34)) - set(marked))
    if missing:
        print("marked classes missing", missing)
        sys.exit(1)
    sp = F(re.findall(NUM, grab("soft_sp_marked.log", r"^marked sum in units of pi squared"))[-1])
    k4 = pair(grab("soft_k4_marked.log", r"^marked sum pi2"))
    for c in range(10, 34):
        print("marked class", c, *marked[c])
    A1 = sp + k4[0] + sum(v[0] for v in marked.values())
    B1 = k4[1] + sum(v[1] for v in marked.values())
    print("marked 34 classes", A1, B1)
    s = sign(A1, B1)
    print("sign of [tau^3] D O_4(x)[x^3] / pi^2", s[0], "series terms", s[1])
    u6 = (F(1875129833153, 1645998260226445125000) - F(12288, 13) * A, -F(12288, 13) * B)
    rhs = F(69021433724841975719, 2108582388870423672612656250)
    K7 = (384**2 * A1, 384**2 * B1)
    u7 = ((rhs + 6 * u6[0] - K7[0]) / 210, (6 * u6[1] - K7[1]) / 210)
    print("u6", *u6)
    print("tau3 K7", *K7)
    print("u7", *u7)
    s = sign(*u7)
    print("sign of u7", s[0], "series terms", s[1])
    lo, hi = bounds(12)
    print("u7 interval", float(u7[0] + u7[1] * lo * lo), float(u7[0] + u7[1] * hi * hi))


if __name__ == "__main__":
    main()
