"""Exact Laurent moments checked by spatial divergence and polynomiality."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod


def add(*args):
    out = defaultdict(F)
    for poly in args:
        for key, value in poly.items():
            out[key] += value
    return {k: v for k, v in out.items() if v}


def shift(poly, scalar, *degrees):
    return {
        tuple(x + y for x, y in zip(key, degrees)): coeff * scalar
        for key, coeff in poly.items()
        if coeff * scalar
    }


def multiply(left, right):
    return add(*(shift(left, coeff, *key) for key, coeff in right.items()))


def derivative(poly, i):
    out = {}
    for key, coeff in poly.items():
        if key[i]:
            new = list(key)
            new[i] -= 1
            out[tuple(new)] = key[i] * coeff
    return out


def moment(power, n):
    # z^i R^{m+1/2} is encoded by (i,m).
    out = defaultdict(F)
    for (j, r), coeff in power.items():
        m = j + r + 1
        value = F((-1) ** n * factorial(r), factorial(n))
        value *= prod(F(3, 2) + k for k in range(j))
        value /= prod(F(5, 2) + k for k in range(j + r))
        value *= prod(F(1, 2) + m - k for k in range(n))
        out[-r - 1, m - n] += coeff * value
    return add(out)


def action(hamiltonian, value):
    out = defaultdict(F)
    for (p, s), a in hamiltonian.items():
        for (i, m), b in value.items():
            if p + i - 1 < 0:
                out[p + i - 1, m + s - 1] += a * b * (s * i - p * (m + F(1, 2)))
    return add(out)


def series(p, s, powers):
    h = [{(p, s): F(1)}]
    m = [moment(power, n) for n, power in enumerate(powers)]
    variation = [{}]
    for n in range(1, len(m)):
        corr = {}
        for (i, j), coeff in action(h[0], m[n]).items():
            if i == -2:
                corr[0, j] = coeff / j
            elif i == -1:
                corr[1, j] = coeff / (j + F(3, 2))
        h.append(corr)
        delta = add(*(action(h[i], m[n - i]) for i in range(n + 1)))
        for k in range(2, n + 1):
            val = moment(multiply(powers[k - 1], variation[n - k + 1]), k)
            delta = add(delta, shift(val, -k, 0, 0))
        variation.append({})
        for (i, j), coeff in delta.items():
            r = -i - 1
            assert r >= 2 and j >= r
            key = j - r, r
            variation[n][key] = coeff / moment({key: 1}, 1)[i, j]
    return h, variation


def spatial_substitution(h, powers, n, axis):
    # Substitute R = q + zy + lambda P in dH/dR or dH/dz.
    out = defaultdict(F)
    for l in range(n + 1):
        for (p, s), coeff in derivative(h[l], axis).items():
            k = n - l
            for t in range(s - k + 1):
                factor = coeff * comb(s, k) * comb(s - k, t)
                for (j, r), value in powers[k].items():
                    out[p + t, s - k - t + j, t + r] += factor * value
    return add(out)


def check_lift(hamiltonian, variation, powers):
    # Spatial coordinates (z,q,y). V = a d_z + u E_x + c d_y.
    potential = {(0, j, r): v for (j, r), v in powers[1].items()}
    pq = derivative(potential, 1)
    py = derivative(potential, 2)
    u, c = {}, {}
    for n in range(len(powers)):
        a = spatial_substitution(hamiltonian, powers, n, 1)
        minus_b = spatial_substitution(hamiltonian, powers, n, 0)
        delta = {(0, j, r): v for (j, r), v in variation[n].items()}
        target = add(
            delta,
            shift(minus_b, -1, 0, 0, 0),
            shift(a, -1, 0, 0, 1),
            shift(multiply(u, pq), -2, 0, 1, 0),
            shift(multiply(c, py), -1, 0, 0, 0),
        )
        rhs = add(
            shift(derivative(a, 0), -1, 0, 0, 0),
            shift(derivative(target, 2), -1, -1, 0, 0),
        )
        raw = defaultdict(F)
        for (i, j, r), value in rhs.items():
            while r >= 0:
                value /= 2 * j + 3
                raw[i, j, r] += value
                value *= 2 * r
                i, j, r = i - 1, j + 1, r - 1
        u = add(raw)
        c = shift(add(target, shift(u, -2, 0, 1, 0)), 1, -1, 0, 0)
        assert all(i >= 0 for i, j, r in set(u) | set(c))
        div = add(
            derivative(a, 0),
            derivative(c, 2),
            shift(u, 3, 0, 0, 0),
            shift(derivative(u, 1), 2, 0, 1, 0),
        )
        assert not div
        assert add(shift(u, 2, 0, 1, 0), shift(c, 1, 1, 0, 0)) == target


def check():
    for poly in [
        {(0, 2): F(1), (0, 3): F(2), (1, 2): F(-3)},
        {(0, 2): F(-2), (2, 2): F(1), (1, 4): F(3), (0, 6): F(1)},
    ]:
        powers = [{(0, 0): F(1)}]
        for _ in range(4):
            powers.append(multiply(powers[-1], poly))
        count = 0
        terms = 0
        for p, s in product(range(2, 9), range(4)):
            h, variation = series(p, s, powers)
            check_lift(h, variation, powers)
            for n, value in enumerate(variation):
                predicted = 0
                if (p, s, n) == (2, 0, 1):
                    predicted = -6 * poly.get((0, 3), 0)
                if (p, s, n) == (3, 0, 2):
                    predicted = F(24, 5) * poly[0, 2] ** 2
                assert value.get((0, 2), 0) == predicted
            count += 1
            terms += sum(map(len, variation))
        print("generators:", count, "order:", len(powers) - 1, "terms:", terms)


if __name__ == "__main__":
    check()
