"""Independent finite torus character proof for the two combined minors."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3] / "explore/sugra-11d-qme"
THIRD = ROOT / "curvature-coupling/third-order"
ORDER = 19


def patterns():
    for m in (10, 11):
        for b in range(16 - m if m == 11 else 1):
            for s in range(6):
                total = 5 + 2 * s - b
                if total < m or m == 10 and s != 5:
                    continue
                for row in combinations_with_replacement(range(1, total - m + 2), m):
                    if sum(row) != total:
                        continue
                    forms = sum(cost % 2 for cost in row)
                    shift = 1 + forms - b
                    assert shift % 2 == 0
                    # After removal of a determinant power and multiplication
                    # by the two Weyl denominators, no exponent reaches -19.
                    assert 4 + shift // 2 + m - forms + (s != 0) + b < ORDER
                    yield m, b, s, tuple(Counter(row).items())


ROWS = list(patterns())


def current_patterns():
    for m in (6, 7):
        for row in combinations_with_replacement(range(2, 17 - 2 * (m - 1)), m):
            if sum(row) == 16:
                yield m, 0, 0, tuple(Counter(2 * j - 2 for j in row).items())


CURRENT = list(current_patterns())


def ambient(b, s, cells):
    size = comb(5, s) * comb(9 + b, b)
    for cost, count in cells:
        j = 1 + cost // 2
        if cost % 2:
            dim = 5 * comb(5 + j, 4) - comb(6 + j, 4)
            size *= comb(dim + count - 1, count)
        else:
            dim = 5 * comb(4 + j, 4) - comb(3 + j, 4)
            size *= comb(dim, count)
    return size


def fields():
    p = 10**7 - (10**7 - 1) % ORDER
    while True:
        p += ORDER
        if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            continue
        for seed in range(2, p):
            base = pow(seed, (p - 1) // ORDER, p)
            if base != 1:
                assert pow(base, ORDER, p) == 1
                yield p, base
                break


def evaluate(p, base):
    roots = [pow(base, k, p) for k in range(ORDER)]
    inverse = [0] + [pow(k, -1, p) for k in range(1, 12)]

    def at_point(x):
        @cache
        def power(l):
            return sum(roots[i * l % ORDER] for i in x) % p

        @cache
        def h(j, l):
            if j == 0:
                return 1
            return (
                inverse[j]
                * sum(power(k * l) * h(j - k, l) for k in range(1, j + 1))
                % p
            )

        @cache
        def letter(c, l):
            if c == -2:
                return (power(-l) ** 2 - power(-2 * l)) * inverse[2] % p
            if c == -1:
                return power(-l)
            j = 1 + c // 2
            if c % 2:
                return (h(j + 1, l) * power(l) - h(j + 2, l)) % p
            return (h(j, l) * power(-l) - h(j - 1, l)) % p

        @cache
        def pleth(c, count):
            if count == 0:
                return 1
            exterior = c == -1 or c > 0 and c % 2 == 0
            return (
                inverse[count]
                * sum(
                    (-1 if exterior and k % 2 == 0 else 1)
                    * letter(c, k)
                    * pleth(c, count - k)
                    for k in range(1, count + 1)
                )
                % p
            )

        weyl = prod(1 - roots[(i - j) % ORDER] for i in x for j in x if i != j) % p
        for m, b, s, cells in ROWS:
            value = pleth(-2, b) * pleth(-1, s) * prod(pleth(c, t) for c, t in cells)
            yield (m, b, s), weyl * value % p
        for m, b, s, cells in CURRENT:
            value = (power(1) if m == 7 else 1) * prod(pleth(c, t) for c, t in cells)
            yield (m, b, s), weyl * value % p

    sums = Counter()
    for x in combinations(range(ORDER), 5):
        if sum(x) % ORDER:
            continue
        for key, value in at_point(x):
            sums[key] += value
    return {k: v * pow(ORDER**4, -1, p) % p for k, v in sums.items()}


def exact():
    bound = Counter()
    for m, b, s, cells in ROWS:
        bound[m, b, s] += ambient(b, s, cells)
    for m, b, s, cells in CURRENT:
        bound[m, b, s] += (5 if m == 7 else 1) * ambient(b, s, cells)
    dims = Counter()
    modulus = 1
    for p, base in fields():
        values = evaluate(p, base)
        assert values.keys() == bound.keys()
        for k, v in values.items():
            dims[k] += modulus * ((v - dims[k]) * pow(modulus, -1, p) % p)
        modulus *= p
        if modulus > max(bound.values()):
            break
    assert all(0 <= dims[k] <= limit for k, limit in bound.items())
    print(
        "Character modulus",
        modulus,
        "exceeds all ambient dimensions",
        max(bound.values()),
    )
    return dims


def slots(code):
    while code:
        cost = int(code[0])
        assert 1 <= cost <= 8
        size = 3 + cost // 2 + cost % 2
        assert len(code) >= size
        yield cost, code[1:size]
        code = code[size:]


def validate(m, tests, words):
    assert len(set(tests)) == len(tests)
    profiles = set()
    for row in tests:
        costs = []
        weights = Counter()
        odd = set()
        for cost, digits in slots(row):
            assert set(digits) <= set("01234")
            costs.append(cost)
            k = 1 + cost // 2
            d = digits[:k]
            assert list(d) == sorted(d)
            weights.update(d)
            if cost % 2:
                assert digits[-1] != digits[-2] and set(d) <= set(digits[-2:])
                weights.update(digits[-2:])
            else:
                assert digits[-1] not in d and digits not in odd
                odd.add(digits)
                weights.subtract(digits[-1])
        assert len(costs) == m and sum(costs) == 15
        assert len({weights[i] for i in "01234"}) == 1
        profiles.add(tuple(sorted(costs)))
    compatible = set()
    for row in profiles:
        for i, x in enumerate(row):
            if x > 1:
                compatible.add((True, tuple(sorted(row[:i] + row[i + 1 :] + (x - 1,)))))
            for j in range(i + 1, m):
                compatible.add(
                    (
                        False,
                        tuple(
                            sorted(
                                row[:i] + row[i + 1 : j] + row[j + 1 :] + (x + row[j],)
                            )
                        ),
                    )
                )
    for _, word in words:
        marked = word[0] == "B"
        volumes = ord(word[1]) - 65
        up = Counter([volumes, volumes + 1] if marked else [])
        down = Counter()
        costs = []
        for cost, digits in slots(word[2:]):
            costs.append(cost)
            labels = [ord(x) - 65 for x in digits]
            if not cost % 2:
                up[labels[0]] += 1
                labels = labels[1:]
            down.update(labels)
        assert len(costs) == m - 1 + marked and sum(costs) == 15 - marked
        assert (marked, tuple(sorted(costs))) in compatible
        assert all(n == 1 and k >= volumes for k, n in up.items())
        assert down == up + Counter({i: 5 for i in range(volumes)})
    print(
        "Length",
        m,
        "distinct jets, transverse weights and typed words checked",
        len(tests),
    )


def check():
    dims = exact()
    assert [dims[7, 0, 0], dims[6, 0, 0]] == [358, 74]
    print(
        "Seven-vector current dimension",
        dims[7, 0, 0],
        "six-vector scalar dimension",
        dims[6, 0, 0],
    )
    balanced = [
        sum((-1) ** (5 - s) * dims[11, b, s] for s in range(6)) for b in range(5)
    ]
    assert balanced == [9957, 16236, 10553, 3226, 394]
    euler = sum((-1) ** b * count for b, count in enumerate(balanced))
    print("Length 11 balanced dimensions", balanced, "alternating sum", euler)
    raw = [dims[m, 0, 5] for m in (10, 11)]
    assert raw == [17131, 11634]
    sizes = []
    for m in (10, 11):
        lines = (THIRD / f"uniqueness/brackets/minor{m}.txt").read_text().splitlines()
        length, n, marked = map(int, lines[0].split())
        assert length == m and len(lines) == 2 * n + 1 and 0 < marked < n
        columns = [line.split() for line in lines[1 + n :]]
        assert sorted(int(h) for h, _ in columns) == list(range(n))
        assert len({s for _, s in columns}) == n
        assert all(
            s.startswith("B" if i < marked else "A") for i, (_, s) in enumerate(columns)
        )
        validate(m, lines[1 : n + 1], columns)
        sizes.append(n)
    upper = sum(raw) - sum(sizes) - euler
    assert upper == 1
    print(
        "Raw dimensions",
        raw,
        "given combined minor sizes",
        sizes,
        "conditional upper bound",
        upper,
    )


if __name__ == "__main__":
    check()
