"""Compare ordered wheel colours with the polarized three- and five-field tree."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from random import Random

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from closed import wedge
from waves import LABELS as SIX
from waves import P, calculate


def adjoint(x):
    """Infinitesimal action on Lambda^2 of the active block."""
    e = wedge(5, 1)
    return sum(int(x[i, j]) * e[i] @ e[j].T for i in range(5) for j in range(5))


def check(seed):
    rng = Random(seed)

    def signed():
        return rng.choice((-1, 0, 1))

    def skew():
        a = np.array([[signed() for _ in range(5)] for _ in range(5)], dtype=np.int64)
        return a - a.T

    X = [skew() for _ in SIX]
    actions = [adjoint(u) for u in X]
    assert any(np.any(x @ y - y @ x) for x, y in combinations(X, 2))
    v = np.array([[signed() if i != j else 0 for j in range(5)] for i in SIX])
    v[-1] = rng.sample([1, 1, 0, -1, -1], 5)
    R = [u[:, None] * p[None, :] for u, p in zip(v, P)]
    assert 10 * 40**6 < 2**60
    for matrices in (R, X, actions):
        assert all(int(abs(m).sum(axis=1).max()) <= 40 for m in matrices)

    @cache
    def trace(kind, word):
        matrices = {"g": X, "r": R, "a": actions}[kind]
        m = matrices[word[0]]
        for i in word[1:]:
            m = m @ matrices[i]
        return int(m.trace())

    def gauge(vertices):
        if not vertices:
            return F(496)
        # Lambda^2(V5 + 27 trivial) has 27 further copies of V5.
        return F(
            sum(trace("a", w) + 27 * trace("g", w) for w in permutations(vertices)),
            factorial(len(vertices)),
        )

    def amplitude(k):
        integral, closed = calculate(v, k) if k else (F(1), F(0))
        return integral * gauge(tuple(range(k, 6))) / 2 + closed

    def exchange(k):
        values = [0] * 5
        for i, j in combinations(SIX, 2):
            if i < k <= j:
                continue
            tangent = j < k
            pair = trace("r" if tangent else "g", (i, j))
            rest = tuple(s for s in SIX if s not in (i, j))
            for w in permutations(rest):
                types = tuple(s < k for s in w)
                if not any(types):
                    values[int(tangent)] += pair * trace("g", w)
                elif types == (True, True, False, False):
                    values[2] += (
                        pair
                        * (-2 if tangent else 1)
                        * trace("r", w[:2])
                        * trace("g", w[2:])
                    )
                elif all(types):
                    scale = pair * (-2 if tangent else 1)
                    values[3] += scale * trace("r", w)
                    values[4] += scale * trace("r", w[:2]) * trace("r", w[2:])
        return [F(x, 2 * factorial(4)) for x in values]

    rows = []
    for k in (0, 2, 4, 6):
        target = amplitude(k)
        cols = exchange(k)
        # Unknowns in order 1, 6 b2, b3/b1, b4/b1, b5/b1.
        predicted = sum(
            c * x for c, x in zip(cols, (1, -2, F(-1, 4), F(1, 4), F(1, 8)))
        )
        assert predicted == target
        rows.append(cols)
        print("seed", seed, "vectors", k, "wheel", target, "tree", -predicted)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    import sympy as sp

    all_rows = []
    for seed in (391, 119, 714):
        all_rows += check(seed)
    matrix = sp.Matrix(all_rows)
    assert matrix.rank() == 5
    print("rank", matrix.rank(), "including the absolute gauge column")
