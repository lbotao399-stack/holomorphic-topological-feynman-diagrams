"""Character counts, five-tail cohomology before insertion and the final exact count."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
c = run_path(str(here / "check.py"))
chars = c["chars"]
one = chars["one"]
f = c["f"]
Block = c["Block"]
upper = c["upper"]
base = c["base"]


@cache
def alt(m, x, u):
    """Coefficient of the exterior Hilbert series in m labels, degrees x,u."""
    if x < 0 or u < 0:
        return 0
    if not m:
        return int(x == u == 0)
    out = sum(
        (-1) ** (i + 1) * alt(m - i, x - i * a, u - i * b)
        for i in range(1, m + 1)
        for a in range(x // i + 1)
        for b in range(u // i + 1)
    )
    assert out % m == 0
    return out // m


def centered(m, x, u):
    return alt(m, x, u) - alt(m, x - 1, u) - alt(m, x, u - 1) + alt(m, x - 1, u - 1)


def normal():
    print("order first second third Euler")
    for x, target in enumerate((60, 357, 909, 1569, 2085)):
        a = centered(6, x, 37)
        b = sum(centered(6, x - i, 38) for i in range(1, 6))
        d = sum(
            centered(6, x - i - j, 39) for i in range(1, 6) for j in range(i + 1, 6)
        )
        assert a - b + d == target
        print(x, a, b, d, target)
    print("seven labels", alt(7, 0, 36), alt(7, 0, 35), centered(7, 0, 36))
    assert centered(7, 0, 36) == 26


def split():
    R = []
    print("order pair triple two-pairs four-one three-two split upper T5")
    for d, r in enumerate((111, 241, 326, 370, 388, 405, 424)):
        pair = sum((d - 3 * j) // 2 + 1 for j in range(d // 3 + 1))
        triple = (d // 2 + 1) * f(39) + ((d + 1) // 2) * f(37)
        pairs = 10 * (d + 1)
        four = sum(one(4, i, 42) for i in range(min(3, d) + 1))
        tp = sum(
            f(42 - 2 * k - i) for k in range(1, 21) for i in (3, 5) if i <= 3 + 2 * d
        )
        assert pair + triple + pairs + four + tp == r
        u = chars["fixed"](5, d, 42) - r
        R.append(u)
        print(d, pair, triple, pairs, four, tp, r, u)
    assert R == [53, 164, 354, 455, 384, 228, 60]
    return R


def profiles():
    yield 2, 0, 0, 0, 1
    yield 2, 1, 0, 0, 1
    yield 2, 2, 0, 0, 1
    yield 2, 3, 0, 0, 1
    for d in (0, 1):
        for k in range(3):
            yield 3, k, d, 0, f(39 - 2 * d)
    for v in range(2, 22, 2):
        for k in (0, 1):
            yield 2, k, 0, v, 1
    for d in range(4):
        for k in (0, 1):
            yield 4, k, d, 0, one(4, d, 42)
    for v in range(2, 40, 2):
        for d in range(2):
            if h := f(39 - v - 2 * d):
                yield 3, 0, d, v, h
    for d, u in enumerate(split()):
        yield 5, 0, d, 0, u


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    normal()
    for w in range(21):
        for q in range(6):
            base["hom"](q, w)
        base["solve"].cache_clear()
        base["hom"].cache_clear()
    print("n k d v copies minimum-degree D contracted dimensions positive cohomology")
    total = Counter()
    for n, k, d, v, h in profiles():
        start = n + 2 * k + 3 * int(bool(v)) + 7
        sizes = []
        found = []
        for q in range(4):
            A = Block(n, k, 5, d, start + q, v)
            assert A.q == q and A.D <= 30
            N, i, o = upper(A)
            sizes.append(N)
            if N > i + o:
                found.append((start + q, N - i - o))
        assert len(found) <= 1
        if found:
            j, r = found[0]
            assert sum((-1) ** (j - start + i) * a for i, a in enumerate(sizes)) == r
            total[A.profile.m, j] += r * h
        print(n, k, d, v, h, start, A.D, *sizes, found)
    expected = {
        (2, 11): 3,
        (3, 12): 19,
        (4, 12): 181,
        (4, 13): 55,
        (5, 13): 973,
        (5, 14): 16,
    }
    assert total == expected
    total[6, 13] = 2085
    total[7, 14] = 26
    print("m degree dimension")
    for k, u in sorted(total.items()):
        print(*k, u)
    chi = sum((-1) ** (j + 1) * u for (m, j), u in total.items())
    print("negative Euler characteristic", chi)
    assert chi == 2874


if __name__ == "__main__":
    main()
