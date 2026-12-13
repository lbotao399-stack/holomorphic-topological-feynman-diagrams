"""Exact coefficients of every two-path composition with axial Cartan waves."""

from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod
from flint import fmpq as Q

ZERO = (0, 0, 0)
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def add(*args):
    return tuple(map(sum, zip(*args)))


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q))


@cache
def splits(p):
    return [
        (r, sub(p, r), prod(map(comb, p, r)))
        for r in product(*(range(i + 1) for i in p))
    ]


@cache
def triangle(x, y, r, s):
    """Integral u^x v^y (1-u)^r (1-v)^s over 0 < u < v < 1."""
    return sum(
        Q((-1) ** (i + j) * comb(r, i) * comb(s, j), (1 + x + i) * (2 + x + y + i + j))
        for i, j in product(range(r + 1), range(s + 1))
    )


@cache
def beta(i, j):
    return Q(factorial(i) * factorial(j), factorial(i + j + 1))


def pop(items):
    for k, item in enumerate(items):
        yield (-1) ** k, item, items[:k] + items[k + 1 :]


@cache
def net(jets, waves, end):
    # Total degree in each coordinate supplied by density determinants
    # and differentiated input columns, less required external powers.
    return sub(add((len(jets),) * 3, *jets), add(end or ZERO, *waves))


@cache
def suffix(p, jets, waves, end, cut):
    """Coefficient with incoming load to power p and left source still free.

    cut counts steps before the bridge to the outer path. -1 means
    the bridge has been crossed. The special end is None only for an outer
    path with two Cartan endpoints.
    """
    x = add(p, net(jets, waves, end))
    if min(x) < 0:
        return Q(0)
    if cut == -1 and (end == ZERO or ZERO in waves) and jets:
        # An undifferentiated zero source in a positive path vanishes.
        return Q(0)
    if cut == 0:
        # Inner terminal load is X + L_outer. First outer wave starts
        # a fresh transfer at X_outer. Keep every binomial term.
        r = sub(p, x)
        if min(r) < 0:
            return Q(0)
        return prod(map(comb, p, r)) * start(r, jets, waves, end, -1)
    if not jets:
        assert cut == -1
        if end is None:
            assert len(waves) == 1
            return Q(prod(map(comb, p, waves[0])))
        assert not waves
        return Q(prod(map(comb, p, end)))
    total = Q(0)
    for sw, w, tail in pop(waves):
        if w == ZERO:
            continue
        axis = next(i for i, t in enumerate(w) if t)
        power = w[axis]
        # det(X, b, L') = sign X_i b_axis L'_k
        for i, k, sign in (
            ((axis - 1) % 3, (axis + 1) % 3, 1),
            ((axis + 1) % 3, (axis - 1) % 3, -1),
        ):
            if not x[i]:
                continue
            # end is None means the outer path terminates with a
            # Cartan wave and the last input is the fixed special jet.
            choices = pop(jets)
            if end is None and len(jets) > 1:
                choices = ((sg, j, rr + (jets[-1],)) for sg, j, rr in pop(jets[:-1]))
            for sj, jet, rest in choices:
                for r, h, mult in splits(p):
                    # L = w L' + (1-u) X + (1-v) b
                    pp = add(r, jet, UNIT[k])
                    xx = add(pp, net(rest, tail, end))
                    if min(xx) < 0:
                        continue
                    low = max(0, power - 1 - xx[axis])
                    high = min(power - 1, h[axis])
                    if low > high:
                        continue
                    child = suffix(pp, rest, tail, end, max(-1, cut - 1))
                    if not child:
                        continue
                    value = Q(0)
                    for s in range(low, high + 1):
                        t = power - 1 - s
                        value += (
                            comb(h[axis], s)
                            * comb(xx[axis], t)
                            * triangle(sum(xx) - t, t, sum(h) - s, s)
                        )
                    total += (
                        sign
                        * sw
                        * sj
                        * mult
                        * beta(sum(r), 2 + sum(jet))
                        * value
                        * child
                    )
    return total


def start(p, jets, waves, end, cut):
    assert add(p, net(jets, waves, end)) == ZERO
    return sum(sign * suffix(p, jets, tail, end, cut) for sign, w, tail in pop(waves))


def scalar(jets, waves, end, cut):
    """Start with ordinary input power zero. Try every initial wave."""
    assert len(waves) == len(jets) + 2 and net(jets, waves, end) == ZERO
    if (end == ZERO and cut < len(jets)) or (ZERO in waves and 0 < cut < len(jets)):
        return Q(0)
    return start(ZERO, jets, waves, end, cut)


def partitions(items, k):
    for ids in combinations(range(len(items)), k):
        sign = (-1) ** (sum(ids) - k * (k - 1) // 2)
        yield sign, tuple(items[i] for i in ids), tuple(
            x for i, x in enumerate(items) if i not in ids
        )


def reverse(jets, waves, end, cut):
    """Exceptional input in outer path, exceptional output in inner path."""
    if cut == len(jets) or ZERO in waves or (end == ZERO and cut > 0):
        return Q(0)
    value = Q(0)
    for s1, inside, outside in partitions(jets, cut + 1):
        for s2, inner, outer in partitions(waves, cut):
            for s3, p, rest in pop(inside):
                power = add(p, net(rest, inner, end))
                if min(power) < 0:
                    continue
                weight = suffix(p, rest, inner, end, -1)
                if weight:
                    value += (
                        s1
                        * s2
                        * s3
                        * weight
                        * start(power, outside + (ZERO,), outer, None, -1)
                    )
    return value
