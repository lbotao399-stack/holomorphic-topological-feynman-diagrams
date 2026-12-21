"""Independent Pieri count of all fifth-order minors, through excess three."""
import sys
from collections import Counter
from functools import cache
from pathlib import Path


def transpose(a):
    return tuple(sum(j > i for j in a) for i in range(max(a, default=0)))


@cache
def strip(a, n):
    # Positive n means a horizontal strip, negative a vertical strip.
    if n < 0:
        return tuple(transpose(z) for z in strip(transpose(a), -n))

    def fill(i, left, b):
        if i == len(a):
            if not i or left <= a[-1]:
                yield b + ((left,) if left else ())
            return
        for j in range(1 + min(left, a[i - 1] - a[i] if i else left)):
            yield from fill(i + 1, left - j, b + (a[i] + j,))
    return tuple(fill(0, n, ()))


@cache
def dimensions(factors):
    if not factors:
        return Counter({(): 1})
    result = Counter()
    for a, value in dimensions(factors[:-1]).items():
        for b in strip(a, factors[-1]):
            result[b] += value
    return result


def symmetric(k, extra):
    # h_k[L(V)] with extra letters 0..3. Lie_2=e2,
    # Lie_3=h2 h1-h3, Lie_4=h2 e2, using h for complete and e for elementary.
    if extra == 0:
        yield 1, (k,)
    if extra == 1:
        yield 1, (k - 1, -2)
    if extra == 2:
        yield 1, (k - 1, 2, 1)
        yield -1, (k - 1, 3)
        # Sym^2(e2)=s22+e4.
        yield 1, (k - 2, 2, 2)
        yield -1, (k - 2, 3, 1)
        yield 1, (k - 2, -4)
    if extra == 3:
        yield 1, (k - 1, 2, -2)
        yield 1, (k - 2, -2, 2, 1)
        yield -1, (k - 2, -2, 3)
        # Sym^3(e2)=s33+s2211+e6.
        yield 1, (k - 3, 3, 3)
        yield -1, (k - 3, 4, 2)
        yield 1, (k - 3, -4, -2)
        yield -1, (k - 3, -5, -1)
        yield 1, (k - 3, -6)


def multiplicity(n, action):
    out = Counter()
    extra = n - 12 - action
    assert 0 <= extra <= 3
    for a, b, sign in [(6, 6, 1), (7, 5, -1)]:
        for i in range(extra + 1):
            for x, s in symmetric(a, i):
                for y, t in symmetric(b, extra - i):
                    factors = s + t + (1,) * action
                    for shape, z in dimensions(tuple(sorted(factors, reverse=True))).items():
                        out[shape] += sign * x * y * z
    assert min(out.values()) >= 0
    return +out


def check(path):
    given = {}
    for line in Path(path).read_text().splitlines():
        mode, shape, n, *cols = line.split()
        assert (mode, shape) not in given and len(cols) == int(n)
        given[mode, shape] = int(n)
    for mode, lengths in [('A', range(13, 17)), ('D', range(14, 16))]:
        for n in lengths:
            m = multiplicity(n, 1)
            if mode == 'D':
                actual = multiplicity(n, 0)
                actual.subtract(m)
                assert min(actual.values()) >= 0
                m = +actual
            for shape, count in m.items():
                label = ''.join(format(x, 'x') for x in shape)
                assert given.pop((mode, label)) == count
            print(mode, n, 'partitions', len(m), 'multiplicities', sum(m.values()))
    assert not given


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check(sys.argv[1])
