"""Generate the regular mixed differential in Laurent moment coordinates."""

import array
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import pairwise, product
from math import factorial, prod

MOD = 1009
A = (0, 2)


def inv(t):
    return pow(t, -1, MOD)


HALF = inv(2)
THREE_HALF = 3 * HALF % MOD


@cache
def rising(m):
    return prod(THREE_HALF + k for k in range(m)) % MOD


def add(target, source, factor=1):
    if not factor or not source:
        return
    for key, value in source.items():
        new = (target.get(key, 0) + factor * value) % MOD
        if new:
            target[key] = new
        elif key in target:
            del target[key]


def times(left, right):
    out = defaultdict(int)
    for (k, a), (l, b) in product(left.items(), right.items()):
        out[tuple(sorted(k + l))] += a * b
    return {k: a % MOD for k, a in out.items() if a % MOD}


@cache
def power(j, r, n):
    # [q^j y^r] P^n/n!
    if j < 0 or r < 2 * n:
        return {}
    if n == 1:
        return potential(j, r)
    out = {}
    for i, l in product(range(j + 1), range(2, r - 2 * n + 3)):
        add(out, times(potential(i, l), power(j - i, r - l, n - 1)), inv(n))
    return out


def coefficient(j, r, n):
    return (
        (-1) ** n * THREE_HALF * factorial(r) * rising(j + n - 1) * inv(rising(j + r))
    ) % MOD


@cache
def nonlinear(j, r):
    out = {}
    for n in range(max(2, 1 - j), r // 2 + 1):
        add(out, power(j + n - 1, r, n), coefficient(j, r, n))
    return out


@cache
def potential(j, r):
    value = inv(coefficient(j, r, 1))
    out = {((j, r),): value}
    add(out, nonlinear(j, r), -value)
    return out


@cache
def moment(r, m):
    # Nonconstant moments at z^(-r-1) R^(m+1/2). For m>=r use b_{m-r,r}.
    if r < 2 or 2 * m < r + 2:
        return {}
    if m >= r:
        return {((m - r, r),): 1}
    return nonlinear(m - r, r)


def action(p, s, r, m):
    # Scalar coefficient of V_(p,s) on the moment of indices r,m.
    return (-s * (r + 1) - p * (m + HALF)) % MOD


@cache
def compensation(p, s, a, l):
    r, m = p - a, l - s + 1
    out = {}
    factor = action(p, s, r, m) * inv(l + THREE_HALF * a)
    add(out, moment(r, m), factor)
    return out


@cache
def d_even(j, r):
    m = j + r
    out = []
    for p in range(2, 2 * m - r + 2):
        for s in range((2 * m - r + 1 - p) // 2 + 1):
            # The negative of the potential variation.
            poly = {}
            add(poly, moment(r + p - 1, m - s + 1), -action(p, s, r + p - 1, m - s + 1))
            for a, l in product(range(2), range(1, m + 1)):
                other = moment(r + a - 1, m - l + 1)
                if other:
                    value = times(compensation(p, s, a, l), other)
                    add(poly, value, -action(a, l, r + a - 1, m - l + 1))
            out.extend((((p, s),), mon, coeff) for mon, coeff in poly.items())
    return out


def reorder(values):
    if len(set(values)) < len(values):
        return 0, ()
    inversions = sum(x > y for i, x in enumerate(values) for y in values[i + 1 :])
    return (-1) ** inversions, tuple(sorted(values))


@cache
def d_odd(p, s):
    out = {}
    for i, l in product(range(2, p), range(s + 2)):
        k, m = p + 1 - i, s + 1 - l
        if (i, l) < (k, m) and (i * m - l * k) % MOD:
            out[((i, l), (k, m)), ()] = (i * m - l * k) % MOD
    for a, m in product(range(2), range(s + 1)):
        k = p + 1 - a
        level = s + 1 - m
        for l in range(level):
            for i in range(a + 2, a + 2 * (level - l) + 1):
                sign, pair = reorder(((i, l), (k, m)))
                if sign:
                    for mon, coeff in compensation(i, l, a, level).items():
                        key = pair, mon
                        out[key] = (
                            out.get(key, 0) + sign * (a * m - level * k) * coeff
                        ) % MOD
    return [(pair, mon, value) for (pair, mon), value in out.items() if value]


def letters(limit):
    result = []
    for p in range(2, (limit + 7) // 2 + 1):
        for s in range((limit + 7 - 2 * p) // 4 + 1):
            result.append((2 * p + 4 * s - 7, p + 4 * s - 5, 1, (p, s)))
    for j in range(limit // 4 + 1):
        for r in range(2, (limit + 4 - 4 * j) // 2 + 1):
            if (j, r) != A:
                result.append((4 * j + 2 * r - 4, 4 * j + 3 * r - 4, 0, (j, r)))
    return sorted(result)


def basis(T, excess, orders=None):
    options = letters(excess + 4)

    def build(start, budget, weight, exterior, even):
        if (
            budget == 0
            and weight <= 0
            and weight % 2 == 0
            and (orders is None or len(exterior) in orders)
        ):
            yield tuple(sorted(exterior)), tuple(sorted(even)), -weight // 2
        if orders is not None and len(exterior) > max(orders):
            return
        for i in range(start, len(options)):
            e, sw, odd, key = options[i]
            if e > budget:
                if e > 0:
                    break
                continue
            if odd:
                yield from build(
                    i + 1, budget - e, weight + sw, exterior + (key,), even
                )
            else:
                yield from build(i, budget - e, weight + sw, exterior, even + (key,))

    return list(build(0, excess, -5 * T, (), ()))


def differential(value, degree):
    exterior, even, exponent = value
    result = defaultdict(int)

    def contribute(odd, sym, k, coeff):
        if not coeff:
            return
        sign, ordered = reorder(odd)
        if sign:
            new = k + sym.count(A)
            if new >= 0:
                result[ordered, tuple(sorted(t for t in sym if t != A)), new] += (
                    coeff * sign
                )

    for i, pair in enumerate(exterior):
        for other, mon, coeff in odd_terms(*pair, degree):
            contribute(
                exterior[:i] + other + exterior[i + 1 :],
                even + mon,
                exponent,
                (-1) ** i * coeff,
            )
    for variable, power0 in Counter(even).items():
        idx = even.index(variable)
        remain = even[:idx] + even[idx + 1 :]
        for other, mon, coeff in even_terms(*variable, degree):
            contribute(other + exterior, remain + mon, exponent, power0 * coeff)
    for other, mon, coeff in even_terms(*A, degree):
        contribute(other + exterior, even + mon, exponent - 1, exponent * coeff)
    return {k: v % MOD for k, v in result.items() if v % MOD}


@cache
def odd_terms(p, s, degree):
    return [item for item in d_odd(p, s) if len(item[1]) <= degree]


@cache
def even_terms(j, r, degree):
    return [item for item in d_even(j, r) if len(item[1]) <= degree + 1]


def bdegree(value):
    _, sym, k = value
    return len(sym) + k


def write(values):
    data = array.array("I", values)
    assert data.itemsize == 4
    if sys.byteorder != "little":
        data.byteswap()
    sys.stdout.buffer.write(data.tobytes())


def generate(T, n, floor=0):
    e = 4 * T - 4
    spaces = [sorted(basis(T, e + 1 - i, {n - 1 + i}), key=bdegree) for i in range(3)]
    degree = max(bdegree(value) for space in spaces for value in space)
    write([MOD, T, n, degree, floor, *map(len, spaces)])
    for space in spaces:
        write(map(bdegree, space))
    for source, target in pairwise(spaces):
        where = {mon: i for i, mon in enumerate(target)}
        for mon in source:
            vector = differential(mon, degree if bdegree(mon) >= floor else 0)
            block = [len(vector)]
            for output, value in vector.items():
                assert 0 <= bdegree(output) - bdegree(mon) <= degree
                block.extend([where[output], value])
            write(block)


if __name__ == "__main__":
    generate(*map(int, sys.argv[1:]))
