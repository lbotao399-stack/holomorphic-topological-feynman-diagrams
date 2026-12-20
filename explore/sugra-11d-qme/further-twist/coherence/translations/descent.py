"""Exact exterior signs for the five translations and the profile contraction."""

from collections import Counter
from itertools import combinations_with_replacement, permutations
from math import factorial


def exterior(mask, i, wedge):
    bit = 1 << i
    if bool(mask & bit) == wedge:
        return mask, 0
    return mask ^ bit, (-1) ** (mask & (bit - 1)).bit_count()


def clean(poly):
    return {k: v for k, v in poly.items() if v}


def op(poly, i, wedge):
    out = Counter()
    for key, value in poly.items():
        x, sign = exterior(key, i, wedge)
        out[x] += sign * value
    return clean(out)


def add(*args):
    out = Counter()
    for scale, poly in args:
        for key, value in poly.items():
            out[key] += scale * value
    return clean(out)


def translate(poly):
    # Odd source labels 0..4 precede the five odd vector coordinates.
    return add(*((1, op(op(poly, 5 + i, False), i, True)) for i in range(5)))


def exponential(poly):
    total = {}
    for k in range(6):
        assert all(v % factorial(k) == 0 for v in poly.values())
        total = add((1, total), (1, {x: v // factorial(k) for x, v in poly.items()}))
        poly = translate(poly)
    assert not poly
    return total


def unary():
    checks = wrong_sign = fixed = 0
    for mask in range(1024):
        a = {mask: 1}
        b = exponential(a)
        for i in range(5):
            # Compare coefficients of each dynamical derivative individually.
            left = op(b, 5 + i, True)
            extra = op(b, i, True)
            right = exponential(op(a, 5 + i, True))
            assert add((1, left), (1, extra)) == right
            wrong_sign += add((1, left), (-1, extra)) != right
            if mask % 32 == 0:
                assert op(b, 5 + i, False) == op(b, i, False)
                fixed += 1
            checks += 1
    assert (checks, fixed, wrong_sign) == (5120, 160, 2560)
    print(
        "unary", checks, "diagonal insertions", fixed, "opposite sign fails", wrong_sign
    )


def step(poly, size, wedge):
    out = Counter()
    for (mask, powers), value in poly.items():
        for i in range(size):
            target, sign = exterior(mask, i, wedge)
            if not sign or (not wedge and not powers[i]):
                continue
            exp = list(powers)
            exp[i] += 1 if wedge else -1
            out[target, tuple(exp)] += sign * value * (1 if wedge else powers[i])
    return clean(out)


def relative(size, degree):
    checks = exceptional = 0
    for k in range(degree + 1):
        for letters in combinations_with_replacement(range(size), k):
            powers = tuple(letters.count(i) for i in range(size))
            for mask in range(1 << size):
                a = {(mask, powers): 1}
                b = step(step(a, size, True), size, False)
                c = step(step(a, size, False), size, True)
                eigen = k + size - mask.bit_count()
                assert add((1, b), (1, c)) == add((eigen, a))
                exceptional += eigen == 0
                checks += 1
    assert exceptional == 1
    print("relative directions", size, "checked", checks, "exceptional", exceptional)


def det(rows):
    if not rows:
        return 1
    return sum(
        (-1) ** j * a * det([row[:j] + row[j + 1 :] for row in rows[1:]])
        for j, a in enumerate(rows[0])
        if a
    )


def characters():
    # Basis of the sum-zero representation given by e_i - e_last.
    controls = 0
    for length in range(2, 8):
        signed = total = 0
        for perm in permutations(range(length)):
            rows = [
                [int(perm[j] == i) - int(perm[-1] == i) for j in range(length - 1)]
                for i in range(length - 1)
            ]
            sign = (-1) ** sum(
                perm[i] > perm[j] for i in range(length) for j in range(i + 1, length)
            )
            assert det(rows) == sign
            signed += det(rows) ** 5
            total += det(rows) ** 4
            controls += 1
        assert signed == 0 and total == factorial(length)
    print(
        "permutations",
        controls,
        "top relative singlets in five dimensions 0, in four 1",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    unary()
    relative(5, 4)
    relative(10, 1)
    characters()
