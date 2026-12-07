"""Five-field curvature deformation of the strict eleven-dimensional tree complex."""

from itertools import combinations

from flat_vertex import (
    bracket, coefficient, dot, lie_covector, raised_four_form, total, volume,
)


def one_potential(vectors, potentials):
    return coefficient(potentials[0][1], vectors)


def three_potentials(vectors, potentials):
    momenta = tuple(p for p, u in vectors) + tuple(q for q, c in potentials[:2])
    normal = [volume(*momenta, c) for q, c in potentials]
    u, v = (u for p, u in vectors)
    value = 0
    for k, (q, c) in enumerate(potentials):
        field_strength = dot(q, u) * dot(c, v) - dot(q, v) * dot(c, u)
        value += field_strength * normal[(k + 1) % 3] * normal[(k + 2) % 3]
    return value


def five_potentials_times_five(vectors, potentials):
    assert not vectors
    momenta = tuple(q for q, c in potentials[:4])
    normal = [volume(*momenta, c) for q, c in potentials]
    value = 0
    for i, j in combinations(range(5), 2):
        factor = normal[i] * normal[j]
        if not factor:
            continue
        remaining = [k for k in range(5) if k not in (i, j)]
        for marked in remaining:
            first, second = (k for k in remaining if k != marked)
            q1, c1 = potentials[first]
            q2, c2 = potentials[second]
            value += factor * volume(q1, c1, q2, c2, potentials[marked][1])
    return value


def vector_differential(vertex, vectors, potentials):
    """Dual Lie derivative of each marked form and CE bracket of each vector pair."""
    action = 0
    for i, wave in enumerate(vectors):
        others = vectors[:i] + vectors[i + 1:]
        for j, form in enumerate(potentials):
            covector = lie_covector(wave, form)
            if any(covector):
                new = (total(wave[0], form[0]), covector)
                action -= (-1) ** i * vertex(others, potentials[:j] + [new] + potentials[j + 1:])
    brackets = 0
    for i, j in combinations(range(len(vectors)), 2):
        combined = bracket(vectors[i], vectors[j])
        if any(combined[1]):
            others = [v for k, v in enumerate(vectors) if k not in (i, j)]
            brackets += (-1) ** (i + j) * vertex([combined, *others], potentials)
    return action, brackets


def two_form_differential(vertex, vectors, potentials):
    """Polarize g(F wedge F)^sharp/2. The two identical orders remove the half."""
    value = 0
    for i, j in combinations(range(len(potentials)), 2):
        p, c = potentials[i]
        q, d = potentials[j]
        vector = raised_four_form([p, c, q, d])
        if any(vector):
            others = [w for k, w in enumerate(potentials) if k not in (i, j)]
            value += vertex([(total(p, q), vector), *vectors], others)
    return value
