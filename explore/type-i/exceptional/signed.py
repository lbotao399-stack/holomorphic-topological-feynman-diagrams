"""Compare the closed lift CE differential with the five-adjoint hexagon."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product


def parity(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def bracket(a, b):
    return Counter(
        {x + y: u * v for x, u in a.items() for y, v in b.items()}
        | {y + x: -u * v for x, u in a.items() for y, v in b.items()}
    )


def tree(order, split=None):
    labels = [Counter({(i,): 1}) for i in range(7)]
    if split is not None:
        labels[split] = bracket(labels[split], labels[6])
    rest = labels[order[0]]
    for i in order[1:-1]:
        rest = bracket(labels[i], rest)
    return Counter(
        {u + x: v * c for u, v in labels[order[-1]].items() for x, c in rest.items()}
    )


@cache
def det(labels):
    poly = Counter()
    for coord in product(*(range(5) if i >= 5 else (i,) for i in labels)):
        if len(set(coord)) < 5:
            continue
        key = tuple(sorted((i, j) for i, j in zip(labels, coord) if i >= 5))
        poly[key] += parity(coord)
    return poly


@cache
def reduced_poly(first, second):
    out = Counter()
    # b=q wedge lambda, with lambda label 7, q=-sum p.
    for k in range(7):
        if k in second:
            continue
        for a, u in det(first).items():
            for b, v in det((k, 7, *second)).items():
                out[tuple(sorted(a + b))] -= u * v
    return {key: c for key, c in out.items() if c}


def add(out, words, first, second, weight):
    for w, c in words.items():
        for start in range(7):
            p = [(w.index(i) + start) % 7 for i in range(7)]
            a = tuple(p[i] for i in first)
            b = tuple(p[i] for i in second)
            factor = weight * c * parity(p) * parity(a) * parity(b)
            for key, t in reduced_poly(tuple(sorted(a)), tuple(sorted(b))).items():
                out[key] += factor * t


def main():
    # Seven open coefficients and an odd closed one, then ordered edge slots.
    # The last vertex carries the closed coefficient and the two open spectators.
    slots = [("x", i) for i in range(8)] + [
        ("e", i, j) for i in range(6) for j in (0, 1)
    ]
    local = []
    for i in range(5):
        local += [("x", i + 1), ("e", (i - 1) % 6, 1), ("e", i, 0)]
    local += [("x", 0), ("x", 6), ("x", 7), ("e", 4, 1), ("e", 5, 0)]
    wick = parity([slots.index(t) for t in local])
    assert wick == 1
    # In the eta tensor the conservation substitution and mean each give -1.
    heat = -F(1, 120)
    arriving = -F(1, 6)
    disk = -1
    wheelfactor = wick * heat * arriving * disk / 4
    assert wheelfactor == -F(1, 2880)
    print("Wick", wick, "reduced wheel per kappa", wheelfactor)
    full = Counter()
    dH = Counter()
    wheel = Counter()
    for i, t in ((1, 3), (2, 2), (3, 1)):
        for split in range(6):
            terms = tree((0, 1, 2, 3, 4, 5), split)
            for p in product(
                *[(s, 6) if s == split else (s,) for s in (0, 1, 2, 3, 4, 0, 5, i)]
            ):
                add(full, terms, p[:5], p[5:], F(t, 2))
        for split in (0, i):
            # Append the new slot after six: (-1)^6. Keep one crossed derivative term.
            second = tuple(6 if j == split else j for j in (0, 5, i))
            add(dH, tree((0, 1, 2, 3, 4, 5), split), (0, 1, 2, 3, 4), second, t)
    for i, t in enumerate((5, 4, 3, 2, 1)):
        add(wheel, tree((5, 0, 1, 2, 3, 4, 6)), (0, 1, 2, 3, 4), (5, 6, i), t)
    dH = {k: v for k, v in dH.items() if v}
    wheel = {k: F(v, 6) for k, v in wheel.items() if v}
    assert dH == {k: v for k, v in full.items() if v}
    assert len(wheel) == 210
    assert dH == {k: -6 * v for k, v in wheel.items()}
    print("cyclic coefficients", len(wheel), "dH/W", -6)
    # Q(A)=+A², eta first, action -H/(34560 lambda), lambda*kappa=1/2.
    variation = -F(2, 34560) * (-6)
    print("closed-linear counterterm, open variation per kappa", variation)
    assert variation + wheelfactor == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
