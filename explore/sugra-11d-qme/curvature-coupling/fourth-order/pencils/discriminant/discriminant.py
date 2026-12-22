"""Mixed top metric quotient at h=2, M=9. Pure Python, exact over Q.

Word keys are (sorted cubic t exponents, quartic t exponent, extra
quadratic pole index). A missing quartic or extra pole has index -1.
The three poles a,b,c have indices 0,1,2. All words include 1/(abc).
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement


def words(cubics, charge, quartic=False, pole=False):
    for p in range(3) if pole else [-1]:
        for q in range(5) if quartic else [-1]:
            for t in combinations_with_replacement(range(4), cubics):
                count = sum(t) + max(q, 0) - max(p, 0)
                if 2 * count - (3 * cubics + 4 * quartic - 2 * pole) == charge:
                    yield t, q, p


def shear(word):
    """S on symmetric factors and on the extra pole."""
    t, q, p = word
    out = Counter()
    for i, j in enumerate(t):
        if j < 3:
            change = tuple(sorted(t[:i] + (j + 1,) + t[i + 1:]))
            out[change, q, p] -= j + 1
    if 0 <= q < 4:
        out[t, q + 1, p] -= q + 1
    if p >= 1:
        out[t, q, p - 1] += p
    return dict(out)


def horizontal(word):
    """H_{0,1} component on the degree-sixteen source."""
    t, q, p = word
    if p == -1:
        return {(tuple(sorted(t + (q,))), -1, -1): 2 - 3 * q} if q < 4 else {}
    if p in t:
        i = t.index(p)
        return {(t[:i] + t[i + 1:], -1, -1): t.count(p) * (1 - 3 * p)}
    return {}


def add(v, w, coefficient):
    for key, value in w.items():
        v[key] = v.get(key, 0) + coefficient * value
        if not v[key]:
            del v[key]


def eliminate(columns):
    pivots = {}
    for label, column in columns:
        vector, change = dict(column), {label: 1}
        while vector:
            key = min(vector)
            if key not in pivots:
                scale = Fraction(1, vector[key])
                pivots[key] = ({k: x * scale for k, x in vector.items()},
                               {k: x * scale for k, x in change.items()})
                break
            old, basis = pivots[key]
            factor = -vector[key]
            add(vector, old, factor)
            add(change, basis, factor)
    return pivots


source = list(words(7, -1, quartic=True)) + list(words(9, -1, pole=True))
inverse = eliminate((w, shear(w)) for w in source)


def reduce_cocycle(s_component, h_component):
    """Remove S by a boundary and return the corrected H_{0,1} row."""
    residue = {k: v for k, v in s_component.items() if v}
    corrected = {k: v for k, v in h_component.items() if v}
    while residue:
        key = min(residue)
        column, preimage = inverse[key]
        factor = -residue[key]
        add(residue, column, factor)
        for w, value in preimage.items():
            add(corrected, horizontal(w), factor * value)
    return corrected


def discriminant_square():
    # A,B,C,D in the proof are cubic coefficients in increasing t degree.
    disc = {(1, 1, 2, 2): 1, (0, 2, 2, 2): -4, (1, 1, 1, 3): -4,
            (0, 0, 3, 3): -27, (0, 1, 2, 3): 18}
    square = Counter()
    for u, x in disc.items():
        for v, y in disc.items():
            square[tuple(sorted(u + v)), -1, -1] += x * y
    return dict(square)


def detect(s_component, h_component):
    """Read the coefficient of Disc(P)^2 on a closed top metric cochain.

    Closure of the full cochain is a precondition. The check below tests
    the H row only. It does not test omitted components of the cochain.
    """
    h = reduce_cocycle(s_component, h_component)
    coefficient = h.get(((1,) * 4 + (2,) * 4, -1, -1), 0)
    add(h, discriminant_square(), -coefficient)
    if h:
        raise ValueError("corrected H row is not a multiple of Disc(P)^2")
    return coefficient


def main():
    for name, m, charge, quartic, pole, expected in [
        ("S quartic", 7, -1, True, False, (49, 49, 49)),
        ("S extra pole", 9, -1, False, True, (45, 45, 45)),
        ("H01", 8, 0, False, False, (13, 12, 12)),
        ("T02", 8, 2, False, False, (12, 12, 12)),
        ("V1", 9, -3, False, False, (15, 15, 15)),
    ]:
        src = list(words(m, charge, quartic, pole))
        dst = set(words(m, charge + 2, quartic, pole))
        cols = [(w, shear(w)) for w in src]
        assert all(set(column) <= dst for _, column in cols)
        dims = len(src), len(dst), len(eliminate(cols))
        assert dims == expected
        print(name, "source, target, rank", *dims)
    square = discriminant_square()
    result = {}
    for w, value in square.items():
        add(result, shear(w), value)
    assert not result and set(square) == set(words(8, 0))
    assert detect({}, square) == 1
    assert len(source) == len(inverse) == 94
    for w in source:
        assert detect(shear(w), horizontal(w)) == 0
    print("Disc(P)^2 terms", len(square), "shear zero, detector 1")
    print("boundary columns checked", len(source), "detector 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    main()
