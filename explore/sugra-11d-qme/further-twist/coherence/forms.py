"""Exact Whitney and coefficient signs on the ten-fold cover."""

from collections import defaultdict
from itertools import combinations, product
from math import factorial


def sort_sign(word):
    return (-1) ** sum(w > v for j, v in enumerate(word) for w in word[:j])


def normalize(terms, vertices):
    # Pull back and eliminate the barycentric coordinate at the first vertex.
    pivot, rest = vertices[0], vertices[1:]
    result = defaultdict(int)
    for (t, word), c in terms.items():
        if any(i not in vertices for i in word) or t is not None and t not in vertices:
            continue
        if t == pivot:
            coords = [(None, 1), *((j, -1) for j in rest)]
        else:
            coords = [(t, 1)]
        if pivot in word:
            words = [
                (tuple(j if v == pivot else v for v in word), -1)
                for j in rest
                if j not in word
            ]
        else:
            words = [(word, 1)]
        for w, s in words:
            for j, q in coords:
                result[j, tuple(sorted(w))] += c * s * q * sort_sign(w)
    return {k: c for k, c in result.items() if c}


def whitney(indices, vertices):
    raw = {
        (i, indices[:k] + indices[k + 1 :]): (-1) ** k * factorial(len(indices) - 1)
        for k, i in enumerate(indices)
    }
    return normalize(raw, vertices)


def derivative(terms):
    result = defaultdict(int)
    for (j, word), c in terms.items():
        if j is not None and j not in word:
            w = (j, *word)
            result[None, tuple(sorted(w))] += c * sort_sign(w)
    return {k: c for k, c in result.items() if c}


def check_whitney():
    tests = faces = 0
    for size in range(1, 11):
        I = tuple(range(size))
        basis = {
            J: whitney(J, I) for r in range(1, size + 1) for J in combinations(I, r)
        }
        assert basis[I] == {(None, I[1:]): factorial(size - 1)}
        for J, w in basis.items():
            rhs = defaultdict(int)
            for i in I:
                if i not in J:
                    K = tuple(sorted((*J, i)))
                    for key, c in basis[K].items():
                        rhs[key] += c * (-1) ** K.index(i)
                if size > 1:
                    face = I[:i] + I[i + 1 :]
                    assert normalize(w, face) == ({} if i in J else whitney(J, face))
                    faces += 1
            assert derivative(w) == {k: c for k, c in rhs.items() if c}
            tests += 1
    print(
        "Whitney differential identities",
        tests,
        "face restrictions",
        faces,
        "normalized integrals",
        10,
    )


def exponent(x, p):
    # Normal order of all simplex coefficients before the field slots, plus
    # crossing all coefficients by a degree-one operation.
    parity = sum(p)
    for i, p_i in enumerate(p):
        parity += p_i * sum(x[:i])
    return parity


def check_signs():
    derivatives = compositions = bad = 0
    for arity in (1, 2, 3, 12, 13):
        for p in product(range(2), repeat=arity):
            if sum(p) > 9:
                continue
            s = exponent(p, p)
            if arity in (1, 2, 12) and sum(p) < 9:
                for i in range(arity):
                    changed = (*p[:i], p[i] + 1, *p[i + 1 :])
                    left = s + sum(p[:i])
                    right = exponent(p, changed)
                    assert (left + right) % 2 == 1
                    bad += (left - sum(p) + right - sum(changed)) % 2 == 0
                    derivatives += 1
            for r in (1, 2, 12):
                if arity - r + 1 not in (1, 2, 12):
                    continue
                for i in range(arity - r + 1):
                    inner = p[i : i + r]
                    outer = (*p[:i], sum(inner), *p[i + r :])
                    outer_fields = (*p[:i], sum(inner) + 1, *p[i + r :])
                    nested = exponent(inner, inner) + exponent(outer_fields, outer)
                    direct = s - sum(p) + sum(p[:i])
                    assert (nested - direct) % 2 == 0
                    compositions += 1
    assert derivatives == bad
    print(
        "Leibniz signs",
        derivatives,
        "missed odd-operation sign failures",
        bad,
        "compositions",
        compositions,
    )


check_whitney()
check_signs()
