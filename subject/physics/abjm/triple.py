"""Three independent marks, neutral bilinears, and a nonzero filtered differential.

Run from this directory. Rebuild the T=1 integrals before doing any Wick sums.
The variables s_i are odd and ordered on the left of the final expression.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product

import sympy as sp

from jets import (
    CHARGES,
    covariant,
    kernels,
    model,
    mono,
    padd,
    pmul,
    pscale,
    psum,
    ranks,
)

UNITS = tuple(
    (i, j) for i, j in product(range(4), repeat=2) if CHARGES[i] == CHARGES[j]
)
ZERO = (0,) * 5


def phi(i, j=0):
    return (f"p{i}", 0, j)


def psi(i, j=0):
    return (f"s{i}", 0, j)


def prepare(table, k=1):
    eng = model((k, -k), table)
    # 4..6 are the three (a,b_aux) pairs. 7..9 have only the odd
    # spectators s_i. No even partner of any s_i is in the inputs.
    eng.A.par_phi.extend([0] * 6)
    return eng


def marked(eng, sources, root=(), *, stats=None):
    """hat coefficient. Integrate s_i X_i a_i, and use b_1 b_2 b_3 B at the root."""
    assert len(sources) == 3
    th = eng.th
    rows = [
        (psi(7 + i), psi(u), phi(v), phi(4 + i)) for i, (u, v) in enumerate(sources)
    ] + [tuple(psi(4 + i) for i in range(3)) + root]
    out = {}
    for edges, (moments, _) in eng.K.items():
        if any((i, 3) not in edges for i in range(3)):
            continue
        choices = []
        for i, j in edges:
            choices.append(
                [
                    ((i, u), (j, v))
                    for u, x in enumerate(rows[i])
                    for v, y in enumerate(rows[j])
                    if th.eta(x, y) and (j != 3 or (x, y) == (phi(4 + i), psi(4 + i)))
                ]
            )
        for legs in product(*choices):
            if len({p for pair in legs for p in pair}) < 10:
                continue
            moment = moments[ZERO]
            image = eng._term(rows, [1], edges, legs, None, moment)
            for word, coeff in image.items():
                # The s_i are constant parameters rather than fields:
                # discard any derivative and move them to the front.
                front = tuple(psi(7 + i) for i in range(3))
                rest = tuple(x for x in word if x not in front)
                if len(word) - len(rest) != 3:
                    continue
                sign, key = eng.A.canon(front + rest)
                assert key == word
                padd(out, rest, coeff * sign)
                if stats is not None:
                    stats[(edges, tuple(moment.items()), sign * coeff)] += 1
    return out


def symmetric(units):
    value = Counter()
    for p in permutations(range(3)):
        (i, j), (k, l), (u, v) = (units[t] for t in p)
        if j == k and l == u:
            value[i, v] += 1
    return {pair: c for pair, c in value.items() if c}


def formula(A, units, root=()):
    return psum(
        *(
            mono(A, psi(i, 1), phi(j, 1), *root, coeff=F(c, 3))
            for (i, j), c in symmetric(units).items()
        )
    )


def test(eng):
    A = eng.A
    top = tuple(psi(i) for i in range(4))
    root = mono(A, *top)
    assert not eng.Q0(root) and not eng.Q2(root)
    for i, j in UNITS:
        x = mono(A, psi(i), phi(j))
        assert not eng.Q0(x) and not eng.Q2(x)
        assert not pmul(A, x, root)
    trip = ((0, 0), (0, 1), (1, 1))
    stats = Counter()
    explicit = marked(eng, trip, top, stats=stats)
    print("one triple, ordered contributions", dict(stats))
    print("s_1 s_2 s_3 removed, canonical order", explicit)
    assert explicit == formula(A, trip, top) and len(explicit) == 1
    for units in product(UNITS, repeat=3):
        for y in [(), top]:
            val = marked(eng, units, y)
            assert val == formula(A, units, y), (units, y, val, formula(A, units, y))
            # For the filled root, every term has a differentiated matter
            # scalar and no undifferentiated scalar, hence no ideal component.
            if y:
                assert all(
                    all(not x[0].startswith("p") or x[2] for x in w) for w in val
                )
    print("ordered triples", len(UNITS) ** 3, "roots", 2, "all coefficients agree")
    coordinates = list(combinations_with_replacement(UNITS, 3))
    columns = [marked(eng, units, top) for units in coordinates]
    assert len(columns) == 120 and ranks(columns) == 8
    print("symmetric cube dimension", len(columns), "quotient rank", ranks(columns))
    for start in (0, 4):
        basis = UNITS[start : start + 4]
        x, y, z, w = basis
        sample = ((x, x, x), (x, x, y), (w, w, z), (w, w, w))
        mat = sp.Matrix([[symmetric(u).get(e, 0) for u in sample] for e in basis])
        assert mat == sp.diag(6, 2, 2, 6)
        print(
            "matrix-unit order",
            basis,
            "3 times the map",
            mat.tolist(),
            "det",
            mat.det(),
        )
    for first in (0, 2):
        a, b = first, first + 1
        plus = marked(eng, ((a, b), (b, a), (a, a)), top)
        minus = marked(eng, ((a, b), (b, a), (b, b)), top)
        ans = psum(plus, pscale(minus, -1))
        assert ans == psum(
            mono(A, psi(a, 1), phi(a, 1), *top, coeff=F(1, 3)),
            mono(A, psi(b, 1), phi(b, 1), *top, coeff=F(-1, 3)),
        )
        print("sl2 block", first // 2 + 1, "hatted diagonal coefficients +1/3,-1/3")
    lift = covariant(eng, (1, -1))
    # The filled root kills the d(psi_i) connection term only if psi_i
    # already occurs. The scalar connection contribution need not vanish.
    physical = psum(*(pscale(lift(w), c) for w, c in explicit.items()))
    assert physical and not eng.Q0(physical) and not eng.Q2(physical)
    assert {
        w: c for w, c in physical.items() if all(x[0] != "B" for x in w)
    } == explicit
    print("one lifted target, terms", len(physical), "Q0 and Q2 zero")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    table = kernels(0)
    for edges, (moments, _) in table.items():
        if all((j, 3) in edges for j in range(3)):
            print("root 3", edges, moments[ZERO])
    test(prepare(table))
