"""Polarized fourth Chern form on the strict divergence-free five-dimensional jet algebra."""

from itertools import combinations, permutations
from functools import lru_cache
from random import Random


def determinant(rows):
    # Laplace expansion along the shortest sparse row also handles the frame controls.
    if not rows:
        return 1
    index = min(range(len(rows)), key=lambda i: sum(bool(x) for x in rows[i]))
    rest = rows[:index] + rows[index + 1:]
    return sum(
        (-1) ** (index + j) * x * determinant([r[:j] + r[j + 1:] for r in rest])
        for j, x in enumerate(rows[index]) if x
    )


@lru_cache(maxsize=32768)
def volume(*covectors):
    """Coefficient of their wedge in the given holomorphic volume form."""
    return determinant(list(covectors))


def dot(covector, vector):
    return sum(x * y for x, y in zip(covector, vector))


def total(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scaled(factor, vector):
    return tuple(factor * x for x in vector)


def coefficient(covector, waves):
    momenta, vectors = zip(*waves)
    orientation = volume(covector, *momenta)
    if not orientation:
        return 0
    return orientation * determinant([
        [dot(momentum, vector) for vector in vectors] for momentum in momenta
    ])


def trace_coefficient(waves):
    """Extract the multilinear coefficient of ((tr M^2)^2 - 2 tr M^4)/8."""
    result = 0
    for size in range(1, 5):
        for selection in combinations(waves, size):
            matrix = [[sum(u[i] * p[j] for p, u in selection)
                       for j in range(5)] for i in range(5)]
            assert sum(matrix[i][i] for i in range(5)) == 0
            square = [[dot(row, col) for col in zip(*matrix)] for row in matrix]
            trace2 = sum(square[i][i] for i in range(5))
            trace4 = sum(square[i][j] * square[j][i] for i in range(5) for j in range(5))
            result += (-1) ** (4 - size) * (trace2 ** 2 - 2 * trace4)
    assert result % 8 == 0
    return result // 8


def bracket(first, second):
    p, u = first
    q, v = second
    return total(p, q), total(scaled(dot(q, u), v), scaled(-dot(p, v), u))


def lie_covector(vector_wave, covector_wave):
    p, u = vector_wave
    q, c = covector_wave
    return total(scaled(dot(q, u), c), scaled(dot(c, u), p))


def ward_terms(waves, covector):
    momentum = scaled(-1, total(*(p for p, u in waves)))
    marked = [
        -(-1) ** i * coefficient(lie_covector(wave, (momentum, covector)),
                                  waves[:i] + waves[i + 1:])
        for i, wave in enumerate(waves)
    ]
    vector = [
        (-1) ** (i + j) * coefficient(covector, [bracket(waves[i], waves[j])] +
                                       [wave for k, wave in enumerate(waves) if k not in (i, j)])
        for i, j in combinations(range(5), 2)
    ]
    return marked, vector


def raised_four_form(rows):
    # Interior multiplication into dz^1 ... dz^5 fixes the cofactor signs.
    return tuple((-1) ** i * volume(*(r[:i] + r[i + 1:] for r in rows))
                 for i in range(5))


def cubic_terms(vectors, potentials):
    """Insert the polarized (F wedge F)^sharp, stripping the one common coupling."""
    result = []
    for marked, (q, c) in enumerate(potentials):
        (p1, c1), (p2, c2) = [w for i, w in enumerate(potentials) if i != marked]
        vector = raised_four_form([p1, c1, p2, c2])
        momentum = total(p1, p2)
        assert dot(momentum, vector) == 0
        result.append(coefficient(c, [(momentum, vector), *vectors]))
    return result


def random_covector(rng):
    return tuple(rng.randrange(-2, 3) for _ in range(5))


def transverse_wave(rng):
    while True:
        momentum = random_covector(rng)
        if any(momentum):
            break
    vector = random_covector(rng)
    i = next(i for i, x in enumerate(momentum) if x)
    unit = tuple(int(j == i) for j in range(5))
    return momentum, total(scaled(momentum[i], vector), scaled(-dot(momentum, vector), unit))


def verify_flat():
    frame = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    counts = {}
    for order in permutations(range(4)):
        if any(i == j for i, j in enumerate(order)):
            continue
        waves = [(frame[i], frame[j]) for i, j in enumerate(order)]
        value = coefficient(frame[4], waves)
        assert value == trace_coefficient(waves) and abs(value) == 1
        counts[value] = counts.get(value, 0) + 1

    rng = Random(211103049)
    nonzero_symbols = nonzero_ward_sides = 0
    for _ in range(48):
        waves = [transverse_wave(rng) for _ in range(5)]
        covector = random_covector(rng)
        four = waves[:4]
        momenta = [p for p, u in four]
        value = coefficient(covector, four)
        assert value == determinant([covector, *momenta]) * trace_coefficient(four)
        assert coefficient(total(*momenta), four) == 0
        nonzero_symbols += bool(value)
        marked, vector = ward_terms(waves, covector)
        assert sum(marked) + sum(vector) == 0
        nonzero_ward_sides += bool(sum(marked))
    assert nonzero_symbols and nonzero_ward_sides
    return {
        "frame_determinant_multiplicities": counts,
        "conserving_wave_tests": 48,
        "nonzero_trace_comparisons": nonzero_symbols,
        "ward_tests_with_nonzero_partial_sums": nonzero_ward_sides,
    }
