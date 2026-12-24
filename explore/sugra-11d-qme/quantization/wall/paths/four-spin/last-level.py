"""All 73,542 monomials of the singleton insertion at level thirteen."""

from collections import Counter
from itertools import combinations_with_replacement


def op(mask, powers, insert):
    for i in range(5):
        sign = (-1) ** ((mask % 2**i).bit_count())
        if insert:
            if mask >> i & 1 or not powers[i]:
                continue
            factor, change = powers[i] * sign, -1
        else:
            if not mask >> i & 1:
                continue
            factor, change = sign, 1
        new = powers[:i] + (powers[i] + change,) + powers[i + 1:]
        yield (mask ^ (1 << i), new), factor


def verify():
    total = 0
    for s in range(7):
        q = 13 - 2*s
        tested = 0
        for e in range(1 << 5):
            n = q - e.bit_count()
            if n < 0:
                continue
            for inds in combinations_with_replacement(range(5), n):
                z = tuple(inds.count(i) for i in range(5))
                value = Counter()
                for i in (False, True):
                    for (e2, z2), t in op(e, z, i):
                        assert e2.bit_count() - sum(z2) < 7
                        for k, v in op(e2, z2, not i):
                            value[k] += t*v
                assert value == Counter({(e, z): q})
                tested += 1
        print("cycles, x+l, count", s, q, tested)
        total += tested
    assert total == 73542
    print("total", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
