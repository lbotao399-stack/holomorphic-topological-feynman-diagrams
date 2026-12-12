"""Exact divided-polynomial homotopy on canonical decorated trace sums.

The distinguished H mark remembers the row on which the Jucys--Murphy
polynomial acts. No permutation-group element is expanded independently of
the actual input polynomial. Every state and coefficient is retained.
"""

from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primary import ALG
from polarized import add, cycles, extend, swapped


class ExpansionLimit(RuntimeError):
    pass


def sign_of(order, letters, marks):
    total = 0
    for pos, i in enumerate(order):
        for j in order[pos + 1:]:
            if i > j:
                total += ALG.par[letters[i]] * ALG.par[letters[j]]
                total += marks[i] in "hH" and marks[j] in "hH"
    return (-1)**total


@lru_cache(maxsize=131072)
def canonical(letters, perm, marks):
    blocks = []
    for loop in cycles(perm):
        best, selected, sign = None, None, None
        for pos in range(len(loop)):
            rotation = loop[pos:] + loop[:pos]
            value = tuple((letters[i], marks[i]) for i in rotation)
            local = sign_of(rotation, letters, marks)
            if best is None or value < best:
                best, selected, sign = value, rotation, local
            elif value == best and local != sign:
                return 0, None
        blocks.append((best, selected))
    blocks.sort()
    for (a, _), (b, _) in zip(blocks, blocks[1:]):
        if a == b and sum(ALG.par[letter] + (mark in "hH") for letter, mark in a) % 2:
            return 0, None
    order, pairing = [], []
    for _, block in blocks:
        first = len(order)
        order.extend(block)
        pairing.extend((*range(first + 1, len(order)), first))
    return sign_of(order, letters, marks), (
        tuple(letters[i] for i in order), tuple(pairing),
        "".join(marks[i] for i in order),
    )


def collect(poly, letters, perm, marks, coefficient):
    sign, key = canonical(letters, perm, marks)
    if sign:
        add(poly, key, sign * coefficient)


def star(poly, max_terms=None):
    out = {}
    for (letters, perm, marks), coefficient in poly.items():
        assert marks.count("H") == 1
        row = marks.index("H")
        for j, mark in enumerate(marks):
            if j != row and mark != "x":
                collect(out, letters, swapped(perm, row, j), marks, coefficient)
    if max_terms is not None and len(out) > max_terms:
        raise ExpansionLimit(f"complete star image has {len(out)} terms; limit {max_terms}")
    return out


def inverse_star(poly, k, active, max_terms=None):
    """Apply (k-J)^(-1) by the full polynomial with roots -active,...,active."""
    assert k > active
    divided, value_at_k = {}, 1
    for root in range(-active, active + 1):
        new = {key: value_at_k * value for key, value in poly.items()}
        extend(new, divided, -root)
        extend(new, star(divided, max_terms))
        divided = new
        if max_terms is not None and len(divided) > max_terms:
            raise ExpansionLimit(f"complete divided polynomial has {len(divided)} terms; limit {max_terms}")
        value_at_k *= k - root
    result = {key: Fraction(value, value_at_k) for key, value in divided.items()}
    check = {key: k * value for key, value in result.items()}
    extend(check, star(result, max_terms), -1)
    if check != poly:
        raise ArithmeticError("the full original star inverse identity failed")
    return result


def homotopy(poly, k, max_terms=None):
    if not poly:
        return {}
    source, gradings = {}, set()
    for (letters, perm, marks), coefficient in poly.items():
        assert "H" not in marks
        active = sum(mark != "x" for mark in marks)
        degree = len(marks) - marks.count("y")
        gradings.add((active, degree))
        if not degree:
            continue
        for row, mark in enumerate(marks):
            if mark != "x":
                continue
            distinguished = marks[:row] + "H" + marks[row + 1:]
            collect(source, letters, perm, distinguished,
                    Fraction((-1)**marks[:row].count("h") * coefficient, degree))
    assert len(gradings) == 1, "apply separately at each original endpoint degree"
    active, _ = next(iter(gradings))
    inverse = inverse_star(source, k, active, max_terms)
    out = {}
    for (letters, perm, marks), coefficient in inverse.items():
        collect(out, letters, perm, marks.replace("H", "h"), coefficient)
    if max_terms is not None and len(out) > max_terms:
        raise ExpansionLimit(f"complete homotopy image has {len(out)} terms; limit {max_terms}")
    return out
