"""Projected principal DS descendants of the finite adjoint, over Q."""

from collections import defaultdict
from fractions import Fraction


def add(dest, source, coefficient=1):
    for ij, v in source.items():
        dest[ij] += coefficient * v
        if not dest[ij]:
            del dest[ij]


def commutator(row, column, vector):
    out = defaultdict(int)
    for (i, j), v in vector.items():
        if i == column:
            out[row, j] += v
        if j == row:
            out[i, column] -= v
    return out


def projected(size, alpha):
    # Arakawa-Molev (2.8). Index an entry by the drop in the power of
    # alpha*tau and by the pole order. Store its action on E_{1,N}.
    suffix = [defaultdict(lambda: defaultdict(int)) for _ in range(size + 1)]
    suffix[size][0, 0][0, size - 1] = 1
    for i in reversed(range(size)):
        out = suffix[i]
        for (drop, pole), state in suffix[i + 1].items():
            add(out[drop, pole], state)
            if pole == 1:
                add(out[drop + 1, pole + 1], state, -alpha * pole)
        for j in range(i, size):
            for (drop, pole), state in suffix[j + 1].items():
                if pole < 2:
                    add(out[drop + j - i + 1, pole + 1], commutator(j, i, state))
    return suffix[0]


def extend(rows, state):
    state = defaultdict(int, state)
    while state:
        pivot = min(state)
        if pivot not in rows:
            rows[pivot] = {ij: Fraction(v, state[pivot]) for ij, v in state.items()}
            return
        add(state, rows[pivot], -state[pivot])


def shift(size, power, state):
    out = defaultdict(int)
    for i in range(size - power):
        add(out, commutator(i + power, i, state))
    return out


def ranks(size, extra):
    rows = [{} for _ in range(2 * size - 1)]
    extend(rows[0], {(0, size - 1): 1})
    for degree, state in extra.items():
        extend(rows[degree], state)
    for grade, space in enumerate(rows):
        for state in space.values():
            for power in range(1, min(size, len(rows) - grade)):
                extend(rows[grade + power], shift(size, power, state))
    return [len(space) for space in rows]


def check(size, other):
    t = Fraction(size, size + other)
    poles = projected(size, t - 1)
    highest = {(0, size - 1): 1}
    assert poles[1, 1] == {}
    assert poles[2, 2] == {(0, size - 1): -t * (other + 1)}
    extra = {}
    for degree in range(1, size):
        assert poles[degree + 1, 1] == shift(size, degree, highest)
    for degree in range(1, size - 1):
        state = poles[degree + 2, 2]
        expected = {(i, size - 1 - degree + i): -1 for i in range(degree + 1)}
        expected[0, size - 1 - degree] += (t - 1) * (size - degree - 1)
        assert state == expected and sum(state.values()) < 0
        extra[degree] = state
    trace_zero = [
        size - abs(size - 1 - i) - (i == size - 1) for i in range(2 * size - 1)
    ]
    before = ranks(size, {})
    assert before == [v - (0 < i < size - 1) for i, v in enumerate(trace_zero)]
    after = ranks(size, extra)
    assert after == trace_zero
    return sum(before), sum(after)


if __name__ == "__main__":
    cases = [(n, n + 1) for n in range(2, 17)] + [
        (4, 6),
        (6, 6),
        (6, 9),
        (8, 12),
        (9, 12),
        (12, 18),
        (14, 21),
        (16, 24),
        (18, 24),
        (20, 30),
        (21, 28),
        (24, 36),
    ]
    for n, m in cases:
        before, after = check(n, m)
        print(f"N={n} M={m} first={before} both={after} adjoint={n * n - 1}")
    print(f"projected determinant and exact descendant ranks PASS ({len(cases)} pairs)")
