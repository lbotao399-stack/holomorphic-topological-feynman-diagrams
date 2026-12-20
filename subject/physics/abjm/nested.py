"""Auxiliary displacements, interpolation and off-pole tests at nested intervals."""

from collections import defaultdict
from itertools import product

from flint import nmod_mat
from flint import nmod_poly as Poly

M = 1000003
ONE = Poly([1], M)
ZERO = ONE * 0
t = ONE.left_shift(1)
p = 11


def power(x, n):
    return pow(int(x), n, M)


def intervals(k, h, C, f, g):
    a = [list(range(C - l + 1, C + l + 1)) for l in f]
    if g:
        assert (2 * k) % h == 0
        off = C - 2 * k // h
        a.extend(list(range(off - l, off + l)) for l in g)
    return a


def lift(k, h, C, f, g, phase, r, precision):
    # Auxiliary source at site i equals 1 + r*t*A_i. t^2 is the q/p displacement.
    paths = intervals(k, h, C, f, g)
    q = p * (ONE + t * t)
    invq = q.inverse_series_trunc(precision + 6)
    ip = power(p, -1)

    def aux(i):
        return power(7, i + 25)

    def classical(i):
        if i % 2:
            return phase * power(p, k - h * C - k * i) * power(13, -1) % M
        return 13 * power(p, (k + h) * i) % M

    speeds = []
    edges = []
    for path in paths:
        mass = h * len(path) // 2
        speed = -r * sum(aux(i) for i in path) * power(mass, -1) % M
        speeds.append(speed * ONE)
        prod = 1
        w = []
        for i in path[:-1]:
            prod = prod * classical(i) % M
            sign = 1 - 2 * (i % 2)
            w.append(ONE * power(1 - power(prod, -sign), -1))
        edges.append(w)
        assert prod * classical(path[-1]) % M == 1
    assert len({int(z[0]) for z in speeds}) == len(paths)
    for n in range(1, precision + 1):
        roots = []
        locations = []
        equations = []
        cap = n + 2
        for path, speed, w in zip(paths, speeds, edges):
            z = ONE + t * speed
            for j, i in enumerate(path):
                locations.append(i)
                roots.append(power(p, i) * z)
                factor = (ONE + t * (r * aux(i) % M)) * classical(i)
                gauge = (
                    z.pow_trunc(k + h, cap)
                    if i % 2 == 0
                    else z.pow_trunc(k, cap).inverse_series_trunc(cap)
                )
                equations.append(factor.mul_low(gauge, cap))
                if j < len(w):
                    z = (z * (ONE + w[j].left_shift(2))).truncate(cap + 2)
        for i, j in product(
            [i for i, x in enumerate(locations) if x % 2 == 0],
            [i for i, x in enumerate(locations) if x % 2],
        ):
            u, v = roots[i], roots[j]
            D = ((v - p * u) * (v - ip * u)).truncate(cap + 2)
            N = ((v - q * u) * (v - invq * u)).truncate(cap + 2)
            while not D[0] and not N[0]:
                assert D and N
                D, N = D.right_shift(1), N.right_shift(1)
            assert D[0] and N[0]
            equations[i] = equations[i].mul_low(
                N.mul_low(D.inverse_series_trunc(cap), cap), cap
            )
            equations[j] = equations[j].mul_low(
                D.mul_low(N.inverse_series_trunc(cap), cap), cap
            )
        start = 0
        for row, (path, w) in enumerate(zip(paths, edges)):
            prefix = ONE
            for j, i in enumerate(path):
                prefix = prefix.mul_low(equations[start + j], cap)
                if j < len(w):
                    assert prefix.truncate(n) == ONE
                    a = int(w[j][0])
                    w[j] = w[j] + t**n * (
                        (-int(prefix[n]) * a * (a - 1) * (1 - 2 * (i % 2))) % M
                    )
                else:
                    assert prefix.truncate(n + 1) == ONE
                    change = -int(prefix[n + 1]) * power(h * len(path) // 2, -1) % M
                    speeds[row] = speeds[row] + t**n * change
            start += len(path)
    polys = defaultdict(lambda: [ONE])
    for i, z in zip(locations, roots):
        # Factor in y = holonomy/p^i - 1. Constant term first.
        v = z * power(p, -i) - ONE
        a = polys[i]
        polys[i] = [
            (b - c * v).truncate(precision + 1) for b, c in zip([ZERO] + a, a + [ZERO])
        ]
    return polys


def interpolate(data, precision):
    value = data[0]
    for d in range(1, len(data)):
        data = [x - y for x, y in zip(data[1:], data[:-1])]
        assert not data[0].truncate(min(d, precision + 1))
        value = value + (-1) ** d * data[0]
    return value


def test(k, h, C, f, g, phase=1):
    paths = intervals(k, h, C, f, g)
    sites = {i for row in paths for i in row}
    mult = max(sum(i in row for row in paths) for i in sites)
    prec = 2 * mult + 3
    values = [lift(k, h, C, f, g, phase, r, prec) for r in range(1, prec + 4)]
    restored = {}
    for i in sorted(sites):
        degree = len(values[0][i]) - 1
        inner = ZERO

        for j in range(degree + 1):
            v = interpolate([entry[i][j] for entry in values], prec)

            assert not v.truncate(2 * (degree - j))
            inner = inner + v[2 * (degree - j)] * t**j
        assert inner.gcd(inner.derivative()).degree() == 0, (i, inner)
        if i - 1 in restored:
            low = restored[i - 1]
            assert not inner.gcd(low).degree(), (i, inner, low)
            assert not inner.gcd(low(t - ONE)).degree(), (i, inner, low)
        restored[i] = inner
    weights, diagonal = predicted(k, h, C, f, g, phase)
    for i, inner in restored.items():
        ids = [j for j, path in enumerate(paths) if i in path]
        matrix = nmod_mat(
            [
                [
                    (
                        diagonal[j][i]
                        if j == l
                        else weights[j] * power(weights[j] - weights[l], -1)
                    )
                    % M
                    for l in ids
                ]
                for j in ids
            ],
            M,
        )
        assert matrix.charpoly() == inner
    print(
        "levels",
        (k + h, -k),
        "intervals",
        f,
        g,
        "phase",
        phase,
        "max multiplicity",
        mult,
        "order",
        prec,
        "rank",
        sum(f + g),
    )
    return len(restored)


def predicted(k, h, C, f, g, phase):
    # No interpolation here. Use isolated prefix products and the classical centre force.
    paths = intervals(k, h, C, f, g)
    weights = []
    diagonal = []
    B = phase * power(p, k - h * C) % M
    for path in paths:
        j = path[0] // 2 - 1
        if path[0] % 2:
            j = (path[0] - 1) // 2
            weight = 13 * power(B, j - 1) * power(p, k + h * j * (j + 1) + k * j)
        else:
            weight = power(B, j) * power(p, h * j * (j + 1) - k * j)
        weights.append(weight % M)
        row = {}
        value = 0
        prod = 1
        for i in path:
            row[i] = value
            if i == path[-1]:
                break
            if i % 2:
                prod = prod * B * power(13, -1) * power(p, -k * i) % M
            else:
                prod = prod * 13 * power(p, (k + h) * i) % M
            value += power(1 - power(prod, 2 * (i % 2) - 1), -1)
        shift = -sum(((-k if i % 2 else k + h) * row[i]) for i in path) * power(
            h * len(path) // 2, -1
        )
        diagonal.append({i: (value + shift) % M for i, value in row.items()})
    return weights, diagonal


def main():
    total = 0
    for row in [
        (1, 1, 0, [1, 3], []),
        (1, 2, 0, [1], [2]),
        (1, 1, 0, [1, 3], [1]),
        (2, 1, 0, [1, 3, 5], []),
        (1, 1, 0, [1, 3], [1, 3]),
        (1, 2, 0, [1, 3], [2, 4]),
        (1, 1, 1, [2, 4], [2, 4], -1),
        (1, 1, 0, [1, 3, 5], [1, 3, 5]),
        (1, 2, 0, [1, 3, 5], [2, 4, 6]),
        (1, 1, 1, [2, 4, 6], [2, 4, 6], -1),
        (2, 1, 0, [1, 3, 5, 7], [1, 3, 5]),
        (1, 2, 0, [1, 3, 5, 7], [2, 4, 6, 8]),
    ]:
        total += test(*row)
    print("Prime", M, "local characteristic polynomials checked", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    main()
