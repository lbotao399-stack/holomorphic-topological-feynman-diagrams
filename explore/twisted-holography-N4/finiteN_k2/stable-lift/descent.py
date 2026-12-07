"""Depolarize the finite homotopy, with Koszul signs, on arbitrary N=4 trace words."""

from functools import lru_cache

from primary import ALG
from polarized import add, cycles, delta, extend, homotopy


def order_sign(order, letters, marks):
    count = 0
    for pos, i in enumerate(order):
        for j in order[pos + 1 :]:
            if i > j:
                count += ALG.par[letters[i]] * ALG.par[letters[j]] + (
                    marks[i] == marks[j] == "h"
                )
    return (-1) ** count


@lru_cache(maxsize=65536)
def canonical(letters, perm, marks):
    """Canonical simultaneous slot relabeling, including all negative stabilizers."""
    blocks = []
    for loop in cycles(perm):
        best, start, sign = None, None, None
        for pos in range(len(loop)):
            rotation = loop[pos:] + loop[:pos]
            value = tuple((letters[i], marks[i]) for i in rotation)
            local_sign = order_sign(rotation, letters, marks)
            if best is None or value < best:
                best, start, sign = value, rotation, local_sign
            elif value == best and local_sign != sign:
                return 0, None
        blocks.append((best, start))
    blocks.sort()
    for (first, _), (other, _) in zip(blocks, blocks[1:]):
        if (
            first == other
            and sum(ALG.par[letter] + (m == "h") for letter, m in first) % 2
        ):
            return 0, None
    order, pairing = [], []
    for _, block in blocks:
        first = len(order)
        order.extend(block)
        pairing.extend((*range(first + 1, len(order)), first))
    return order_sign(order, letters, marks), (
        tuple(letters[i] for i in order),
        tuple(pairing),
        "".join(marks[i] for i in order),
    )


def collect(poly, letters, perm, marks, c):
    sign, key = canonical(letters, perm, marks)
    if sign:
        add(poly, key, sign * c)


def trace_chain(terms):
    """Input an ordered trace polynomial; the determinant vacuum is implicit."""
    out = {}
    for words, c in terms.items():
        letters = sum(words, ())
        perm = []
        for word in words:
            i = len(perm)
            perm.extend((*range(i + 1, i + len(word)), i))
        collect(out, letters, tuple(perm), "x" * len(letters), c)
    return out


def endpoint(poly, operation, *args):
    out = {}
    for (letters, perm, marks), c in poly.items():
        for (p, m), weight in operation({(perm, marks): c}, *args).items():
            collect(out, letters, p, m, weight)
    return out


def classical(poly):
    out = {}
    for (letters, perm, marks), c in poly.items():
        parity = marks.count("h")
        for i, letter in enumerate(letters):
            new_perm = tuple(v + (v > i) for v in perm)
            new_perm = new_perm[:i] + (i + 1,) + new_perm[i:]
            new_marks = marks[:i] + "x" + marks[i:]
            for sign, pair in ALG.Q[letter]:
                new = letters[:i] + pair + letters[i + 1 :]
                collect(out, new, new_perm, new_marks, (-1) ** parity * sign * c)
            parity += ALG.par[letter]
    return out


def lift(terms, k, rank):
    """Expand the finite lift of a homogeneous trace polynomial when its sector fits in memory."""
    columns = [trace_chain(terms)]
    while True:
        residual = {key: -c for key, c in classical(columns[-1]).items()}
        if not residual:
            return columns
        n = len(next(iter(residual))[0])
        if k < n:
            raise ValueError("more auxiliary flavours are required by the stable lift")
        if endpoint(residual, delta, k, rank):
            raise ArithmeticError("the next classical residual is not Delta-closed")
        column = {}
        for y_degree in range(n):
            block = {
                key: c for key, c in residual.items() if key[2].count("y") == y_degree
            }
            h = endpoint(block, homotopy, k)
            extend(column, h)
            extend(residual, endpoint(h, delta, k, rank), -1)
        if residual:
            raise ArithmeticError(
                "nonzero terminal component in the physical trace quotient"
            )
        columns.append(column)
