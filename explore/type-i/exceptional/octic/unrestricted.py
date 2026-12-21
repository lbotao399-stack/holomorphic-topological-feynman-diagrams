"""Closed current dimensions at weights ten and fifteen; odd exchange variation."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb


# One nibble per exponent. All coordinates required by the Weyl denominator
# are at most seven. Discard larger coordinates as soon as they arise.
def key(v):
    return sum(1 << (4 * i) for i in v)


@cache
def jets(width, form, power):
    # Degree k derivatives: (k+1,1^(form-1)), multiplicity C(s-1,form-1)
    # on a weight with s positive coordinates.
    bound = 5 * width - form * power
    series = {(0, 0): Counter({0: 1})}
    for k in range(width):
        for letters in combinations_with_replacement(range(5), form + k):
            multiplicity = comb(len(set(letters)) - 1, form - 1)
            if not multiplicity:
                continue
            point = key(letters)
            for a in range(power - 1, -1, -1):
                for j in range(bound + 1):
                    before = series.get((a, j))
                    if not before:
                        continue
                    for r in range(1, power - a + 1):
                        if j + r * k > bound:
                            break
                        m = (
                            comb(multiplicity + r - 1, r)
                            if form == 2
                            else comb(multiplicity, r)
                        )
                        if not m:
                            break
                        after = series.setdefault((a + r, j + r * k), Counter())
                        for weight, value in before.items():
                            w = weight + r * point
                            if not w & 0x88888:
                                after[w] += m * value
    return [series.get((power, j), Counter()) for j in range(bound + 1)]


def sign(p):
    return (-1) ** sum(a > b for a, b in combinations(p, 2))


def count(width, n, m):
    extra = 5 * width - 2 * n - 4 * m
    assert extra >= 0
    r, v = jets(width, 2, n), jets(width, 4, m)
    ans = []
    for h in range(6):
        # The complement of exterior degree h in width^5 loses the last h boxes.
        row = 0
        for p in permutations(range(5)):
            highest = [width + p[i] - i - int(i >= 5 - h) for i in range(5)]
            if min(highest) < 0:
                continue
            idx = sum(value << (4 * i) for i, value in enumerate(highest))
            for k in range(extra - h + 1):
                a, b = r[k], v[extra - h - k]
                if len(a) > len(b):
                    a, b = b, a
                row += sign(p) * sum(
                    value * b.get(idx - weight, 0) for weight, value in a.items()
                )
        assert row >= 0
        ans.append(row)
    result = sum((-1) ** h * dim for h, dim in enumerate(ans))
    print(5 * width, 2 * n + 3 * m, n, m, ans, result)
    return result


def table():
    print("weight length R M exterior degrees integrated")
    # Relevant rows for all primitive counts at 7,12,13 and at 14,15.
    for width, lengths in [(2, (7, 12, 13)), (3, (14, 15))]:
        needed = {t - 3 * j for t, j in product(lengths, range(3))}
        result = {}
        for t in sorted(needed):
            for m in range(t // 3 + 1):
                n, remainder = divmod(t - 3 * m, 2)
                if remainder or 2 * n + 4 * m > 5 * width:
                    continue
                value = count(width, n, m)
                if value:
                    result[n, m] = value
        expected = {} if width == 2 else {(0, 3): 1, (4, 1): 1, (3, 2): 1}
        assert result == expected


def variation():
    # R_i=(p_i,t_i) uses coordinate covectors with the listed one-based indices.
    inputs = [(2, 3), (4, 5), (1, 2), (2, 3), (4, 5)]
    y = [0, 2, -1, 0, 0, 0]
    assert sum(y[p] for p, _ in inputs) == 0

    def vol(i, j, k):
        p = (*inputs[i], *inputs[j], k)
        return sign(p) if len(set(p)) == 5 else 0

    values = Counter()
    for i, j, k, l, m in permutations(range(5)):
        p, t = inputs[k]
        values[vol(i, j, p) * (vol(l, m, p) * y[t] - vol(l, m, t) * y[p])] += 1
    assert values == Counter({-1: 16, 0: 104})
    print(
        "variation",
        sorted(values.items()),
        "sum",
        sum(x * n for x, n in values.items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    table()
    variation()
