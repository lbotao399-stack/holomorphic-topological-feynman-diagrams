"""Finite permutation operators on multilinear one-sided brane chains.

A diagram pairs row i to column perm[i]. Its row mark is x (ordinary),
y (beta m^{-1} alpha), or h (u alpha). Only h is odd. Spectator dyads are even.
"""

from fractions import Fraction
from functools import cache
from itertools import permutations


def add(out, key, value):
    value += out.get(key, 0)
    if value:
        out[key] = value
    else:
        out.pop(key, None)


def extend(out, row, scale=1):
    for key, value in row.items():
        add(out, key, scale * value)


def swapped(perm, i, j):
    result = list(perm)
    result[i], result[j] = result[j], result[i]
    return tuple(result)


def recolor(marks, i, mark):
    return marks[:i] + mark + marks[i + 1 :]


def delta(poly, k, rank, *, keep_y_degree=False):
    """Apply both endpoint contractions, or just the part at fixed y degree."""
    out = {}
    for (perm, marks), coeff in poly.items():
        for i, mark in enumerate(marks):
            if mark != "h":
                continue
            c = coeff * (-1) ** marks[:i].count("h")
            x, y = recolor(marks, i, "x"), recolor(marks, i, "y")
            add(out, (perm, x), k * c)
            if not keep_y_degree:
                add(out, (perm, y), rank * c)
            for j, other in enumerate(marks):
                if j == i or other == "x":
                    continue
                switch = swapped(perm, i, j)
                add(out, (switch, x), -c)
                if other == "y" and not keep_y_degree:
                    add(out, (switch, y), c)
    return out


@cache
def inverse_star(n, k, i, active):
    """Invert k-sum_(j active)(ij) on the right of a permutation.

    A transposition sum on r+1 labels minus that on the r active labels has
    integral spectrum in [-r,r]. Evaluate its inverse by divided differences.
    """
    r = len(active)
    if k <= r:
        raise ValueError("this inverse requires more flavours than active rows")
    unit = tuple(range(n))
    divided, value_at_k = {}, 1
    for root in range(-r, r + 1):
        new = {unit: value_at_k}
        for perm, c in divided.items():
            add(new, perm, -root * c)
            for j in active:
                add(new, swapped(perm, i, j), c)
        divided = new
        value_at_k *= k - root
    return tuple((perm, Fraction(c, value_at_k)) for perm, c in divided.items())


def homotopy(poly, k):
    """Contract the fixed-y-degree differential on positive x+h degree."""
    out = {}
    for (perm, marks), coeff in poly.items():
        active = tuple(i for i, m in enumerate(marks) if m != "x")
        degree = len(perm) - marks.count("y")
        for i, mark in enumerate(marks):
            if mark != "x":
                continue
            target = recolor(marks, i, "h")
            sign = (-1) ** marks[:i].count("h")
            for order, weight in inverse_star(len(perm), k, i, active):
                key = (tuple(perm[j] for j in order), target)
                add(out, key, sign * coeff * weight / degree)
    return out


def primitive(poly, k, rank):
    """Return H and the terminal all-y term with input = Delta(H) + terminal."""
    if not poly:
        return {}, {}
    n = len(next(iter(poly))[0])
    if k < n:
        raise ValueError("the uniform homotopy uses at least one flavour per slot")
    if delta(poly, k, rank):
        raise ValueError("the requested primitive needs a Delta-cycle")
    rest, solution = dict(poly), {}
    for degree in range(n):
        part = {key: c for key, c in rest.items() if key[1].count("y") == degree}
        row = homotopy(part, k)
        extend(solution, row)
        extend(rest, delta(row, k, rank), -1)
        if any(key[1].count("y") <= degree for key in rest):
            raise ArithmeticError("a nonterminal row survived the homotopy")
    return solution, rest


def cycles(perm):
    unseen, result = set(range(len(perm))), []
    while unseen:
        i = min(unseen)
        cycle = []
        while i in unseen:
            cycle.append(i)
            unseen.remove(i)
            i = perm[i]
        result.append(tuple(cycle))
    return result


def alternating(marks):
    n = len(marks)
    return {
        (perm, marks): (-1) ** (n - len(cycles(perm)))
        for perm in permutations(range(n))
    }


def minor_primitive(k, rank):
    """Closed form for the first trace identity at physical rank N, even for k < N+1."""
    n = rank + 1
    result, coefficient = {}, Fraction(1, k)
    for j in range(n):
        extend(result, alternating("y" * j + "h" + "x" * (rank - j)), coefficient)
        coefficient *= Fraction(j - rank, k + j + 1)
    return result
