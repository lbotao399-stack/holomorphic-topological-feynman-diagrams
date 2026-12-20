"""Vertex residues, ordered Miura modes and both simple-root screenings at theta=-m."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations
from math import comb, factorial, prod
from pathlib import Path

spec = spec_from_file_location("period", Path(__file__).with_name("period.py"))
base = module_from_spec(spec)
spec.loader.exec_module(base)


def vertex(a, m, k, D):
    other = [m - r for i, r in enumerate(a) if i != k]
    if any(r < 0 for r in other):
        return F(0)
    return F(base.rising(m + 1 - a[k], sum(other)), D * prod(map(factorial, other)))


def normalized_limit(a, m):
    # Leading nonzero term of each Pochhammer polynomial at theta=-m.
    n = len(a)
    degree = sum(a)
    if degree <= n * m:
        return F(prod(base.rising(-m, r) for r in a), base.rising(-n * m, degree))
    if sum(r > m for r in a) > 1:
        return F(0)
    numerator = prod(
        base.rising(-m, r)
        if r <= m
        else (-1) ** m * factorial(m) * factorial(r - m - 1)
        for r in a
    )
    return F(
        numerator,
        n * (-1) ** (n * m) * factorial(n * m) * factorial(degree - n * m - 1),
    )


def partial_moments(n, m, level, D):
    vertices = {}
    for degree in range(level + 1):
        for a in base.indices(n, degree):
            residues = [vertex(a, m, k, D) for k in range(n)]
            assert sum(residues) == n * normalized_limit(a, m)
            vertices[a] = residues
    moments = {}
    for a in vertices:
        poly = {(0,) * n: 1}
        for i, power in enumerate(a):
            for _ in range(power):
                new = defaultdict(int)
                for j in range(i, n):
                    for exp, coeff in base.multiply_by_power(poly, j, 1):
                        new[exp] += coeff
                poly = new
        moments[a] = [
            sum(coeff * vertices[exp][k] for exp, coeff in poly.items())
            for k in range(n)
        ]
    return moments


def states(N, m, level, c, kappa, D):
    n = N - 1
    moments = partial_moments(n, m, level, D)
    result = [{} for _ in range(n)]

    def append(mon, degree, poly):
        if degree == level:
            for k, state in enumerate(result):
                v = sum(moments[a][k] * coeff for a, coeff in poly.items())
                if v:
                    state[mon] = v
            return
        for i in range(N):
            for r in range(1, level + 1 - degree):
                key = (i, r)
                if mon and key < mon[-1]:
                    continue
                factor = c / (kappa * r * (mon.count(key) + 1))
                new = defaultdict(F)
                for j, sign in ((i, 1), (i - 1, -1)):
                    if 0 <= j < n:
                        for a, coeff in base.multiply_by_power(poly, j, r):
                            new[a] += coeff * sign * factor
                append(mon + (key,), degree + r, new)

    append((), 0, {(0,) * n: F(1)})
    return result, len(moments)


def clean(poly):
    return {a: coeff for a, coeff in poly.items() if coeff}


def screen(state, j, level, q, kappa):
    # V_q translates every creation oscillator and then multiplies by its exponential.
    translated = defaultdict(F)
    for mon, coeff in state.items():
        work = {(): coeff}
        for i, r in mon:
            delta = q * ((i == j + 1) - (i == j))
            nxt = defaultdict(F)
            for rest, value in work.items():
                nxt[rest + ((i, r),)] += value
                if delta:
                    nxt[rest] += delta * value
            work = nxt
        for rest, value in work.items():
            translated[rest] += value
    series = [{(): F(1)}]
    for k in range(1, level):
        nxt = defaultdict(F)
        for r in range(1, k + 1):
            for mon, value in series[k - r].items():
                for i, sign in ((j, 1), (j + 1, -1)):
                    new = tuple(sorted(mon + ((i, r),)))
                    nxt[new] += sign * q * value / (k * kappa)
        series.append(clean(nxt))
    result = defaultdict(F)
    for rest, value in clean(translated).items():
        r = level - 1 - sum(power for _, power in rest)
        if r >= 0:
            for part, v in series[r].items():
                result[tuple(sorted(rest + part))] += value * v
    return clean(result)


def pair(monomial, state, kappa):
    norms = prod(
        factorial(mult) * (kappa * r) ** mult
        for (_, r), mult in Counter(monomial).items()
    )
    return norms * state.get(tuple(sorted(monomial)), 0)


def detector(N, m, j, c):
    # Zero-based sheet labels. Detector uses the unscaled positive currents.
    left = tuple((a, 1) for a in range(N) if a not in (j, j + 1) for _ in range(m))
    work = {left: F((-1) ** len(left))}
    for _ in range(m):
        nxt = defaultdict(F)
        for part, coeff in work.items():
            for i in range(j + 1):
                nxt[tuple(sorted(part + ((i, 2),)))] -= c * coeff
                for h in range(j + 1):
                    nxt[tuple(sorted(part + ((i, 1), (h, 1))))] += coeff
        work = nxt
    return clean(work)


def radial_checks(N, m, c, kappa, D, vectors):
    # Direct charged-Fock residues, with unit oscillator cocycles in the radial order.
    n = N - 1
    cache = {(): ([-1] + [0] * (N - 2) + [1], 0, {(): F(1)})}

    def apply(order):
        if order not in cache:
            j = order[0]
            charges, level, state = apply(order[1:])
            power = (m + 1) * (charges[j] - charges[j + 1])
            output_level = level - 1 - power
            output = charges.copy()
            output[j] += 1
            output[j + 1] -= 1
            result = (
                screen(state, j, output_level + 1, c, kappa)
                if state and output_level >= 0
                else {}
            )
            cache[order] = (output, output_level, result)
        return cache[order]

    nonzero = zero = 0
    for order in permutations(range(n)):
        charges, level, state = apply(order)
        assert charges == [0] * N and level == N * m + 1
        peak = order[0]
        rank = [order.index(j) for j in range(n)]
        if any(rank[j] > max(rank[j - 1], rank[j + 1]) for j in range(1, n - 1)):
            assert not state
            zero += 1
            continue
        expected = defaultdict(F)
        sign = (-1) ** (m * peak)
        for mon, v in vectors[peak].items():
            expected[mon] += D * sign * v
        if peak:
            for mon, v in vectors[peak - 1].items():
                expected[mon] -= D * sign * v
        assert state and state == clean(expected)
        nonzero += 1
    assert nonzero == 2 ** (n - 1)
    return nonzero, zero


def check(N, m):
    n, p, level = N - 1, m + 1, m * N + 1
    D = factorial(n * m) // factorial(m) ** n
    c = F(3, 2)
    kappa = c * c / p
    d = c - kappa / c
    source = [-c] + [F(0)] * (N - 2) + [c]
    eigenvalues = base.eigenvalues(source, d)
    vectors, count = states(N, m, level, c, kappa, D)
    for k, state in enumerate(vectors):
        assert pair(((0, level),), state, kappa) == c
        for j in range(n):
            probe = ((j + 1, 1),) * level
            assert (-1) ** level * pair(probe, state, kappa) == (-1) ** (
                (n - 1) * m
            ) * (j == k) * c**level
        actual = base.action(state, level, [F(0)] * N, kappa, d)
        expected = {
            (s, mon): eig * v
            for s, eig in enumerate(eigenvalues)
            if eig
            for mon, v in state.items()
        }
        assert actual == expected
    radial = radial_checks(N, m, c, kappa, D, vectors)
    matrix = []
    sizes = []
    prefactor = F((-1) ** p * comb(2 * p, p), 2 * D) * 2**m * c ** (N * m)
    for j in range(n):
        bra = detector(N, m, j, c)
        row = []
        common = None
        for k, state in enumerate(vectors):
            assert not screen(state, j, level, -kappa / c, kappa)
            charged = screen(state, j, level, c, kappa)
            entry = int(j == k) - int(j - 1 == k) + int(j == 0)
            readout = sum(
                coeff * pair(mon, charged, kappa) for mon, coeff in bra.items()
            )
            assert readout == prefactor * entry
            row.append(entry)
            if entry:
                quotient = {mon: v / entry for mon, v in charged.items()}
                if common is None:
                    common = quotient
                assert common == quotient
            else:
                assert not charged
        assert common
        sizes.append(len(common))
        matrix.append(row)
    assert base.determinant([[F(e) for e in row] for row in matrix]) == N
    print(
        "N",
        N,
        "m",
        m,
        "level",
        level,
        "residue",
        D,
        "moments",
        count,
        "states",
        [len(v) for v in vectors],
        "Miura modes",
        n * N * (level + 1),
        "opposite zero",
        n * n,
        "same images",
        sizes,
        "det",
        N,
    )
    print(
        "  radial nonzero, zero", radial, "detector scalar", prefactor, "matrix", matrix
    )


if __name__ == "__main__":
    for N, m in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1), (5, 1)]:
        check(N, m)
