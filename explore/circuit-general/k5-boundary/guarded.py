"""Guarded K5 dimension lowering with graph deletion at zero position powers."""

from collections import Counter
from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
from operator import itemgetter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
for sibling in ("k5-uniform", "period-dispatch", "fiveloop", "cores"):
    sys.path.insert(0, str(HERE.parent / sibling))
import k5_dimension as dim
import k5_bridge
import per5
import wheel

E5, E6 = dim.E5, dim.E6
FRAMES = tuple(itemgetter(*(i for i, e in enumerate(E6) if v not in e)) for v in range(6))
RELABELLINGS = tuple(itemgetter(*(dim.I6[tuple(sorted((p[i], p[j])))] for i, j in E6))
                     for p in permutations(range(6)))


def first_rows(q):
    """All allowed stars at vertex zero, modulo permutations of its neighbors."""
    return [star for star in combinations_with_replacement(range(2, q-1), 5)
            if sum(star) == 2*q]


def guarded_classes(q):
    """Enumerate via vertex sums; check the labelled count by orbit-stabilizer."""
    classes = Counter()
    weights = [0]*15

    def extend(i, j):
        if i == 5:
            if sum(weights[k] for k in dim.STARS6[5]) != 2*q:
                return
            if any(sum(weights[k] for k in t) > 2*q-3 for t in dim.TRIANGLES6):
                return
            yield tuple(weights)
            return
        used = sum(weights[dim.I6[tuple(sorted((i, v)))]] for v in range(j) if v != i)
        left = 5-j
        for value in range(max(2, 2*q-used-(q-2)*left), min(q-2, 2*q-used-2*left)+1):
            weights[dim.I6[(i, j)]] = value
            yield from extend(i+1, i+2) if j == 5 else extend(i, j+1)

    for star in first_rows(q):
        weights[:5] = star
        multiplicity = factorial(5) // prod(factorial(n) for n in Counter(star).values())
        for beta in extend(1, 2):
            classes[min(p(beta) for p in RELABELLINGS)] += multiplicity
    for beta, size in classes.items():
        if size * sum(p(beta) == beta for p in RELABELLINGS) != factorial(6):
            raise ArithmeticError("Labelled enumeration disagrees with orbit-stabilizer.")
    return dict(sorted(classes.items()))


def channels(value):
    if set(value) - {"1", "z3", "z5"}:
        raise ArithmeticError(f"Additional scalar period channels: {value}.")
    return tuple(value.get(k, 0) for k in ("1", "z3", "z5"))


@cache
def prism_maps(missing):
    """Face-edge incidences of the bipyramid in per5.PRISM edge order."""
    poles = E5[missing]
    rim = tuple(i for i in range(5) if i not in poles)
    maps = []
    for x, y in (poles, poles[::-1]):
        for r in permutations(rim):
            # Dual face i meets the two sides r[i], r[i+1] of each apex.
            sides = [(x, r[1]), (x, r[0]), (x, r[2]), (y, r[1]), (y, r[0]), (y, r[2]),
                     (r[0], r[1]), (r[1], r[2]), (r[2], r[0])]
            maps.append(itemgetter(*(dim.I5[tuple(sorted(e))] for e in sides)))
    return tuple(maps)


@cache
def wheel_maps(first, second):
    (i, j), (k, l) = E5[first], E5[second]
    if len({i, j, k, l}) != 4:
        raise ValueError("The two omitted edges must be disjoint.")
    hub, = set(range(5)) - {i, j, k, l}
    rim = (i, k, j, l)
    sides = [(hub, v) for v in rim] + list(zip(rim, rim[1:] + rim[:1]))
    return itemgetter(*(dim.I5[tuple(sorted(e))] for e in sides))


@lru_cache(maxsize=32768)
def frame_value(beta, q):
    """J from the ten finite weights in one frame; zero factors are absent."""
    zeros = tuple(i for i, b in enumerate(beta) if b == 0)
    if len(beta) != 10 or sum(beta) != 4*q or any(b < 0 or b >= q for b in beta):
        raise ValueError("Invalid finite-frame weights for the nonnegative representation.")
    alpha = tuple(q-b for b in beta)
    if not zeros:
        value = k5_bridge.k5_period(E5, alpha, q)
    elif len(zeros) == 1:
        powers = min(mapping(beta) for mapping in prism_maps(zeros[0]))
        table = per5.table("prism", q, build=False)
        if table is None:
            raise LookupError(f"No published prism table at level {q}.")
        value = table[powers]
    elif len(zeros) == 2:
        powers = wheel_maps(*zeros)(alpha)
        value = wheel.as_label(wheel.integrate(powers[:4], powers[4:], q))
    else:
        raise ValueError("The deleted edges do not form a matching on five vertices.")
    normalization = Fraction(factorial(q-1), prod(factorial(b-1) for b in beta if b))
    return tuple(c*normalization for c in channels(value))


def lower(beta, q, verify_frames=False):
    """Sum all 130 J terms. With verify_frames, compare each in six frames."""
    beta = tuple(beta)
    if min(beta) < 2:
        raise ValueError("All fifteen original position weights must be at least two.")
    total = [Fraction(0) for _ in range(3)]
    deletions = Counter()
    for shifted, coefficient in dim.lower_completed(beta, q):
        deletions[shifted.count(0)] += 1
        value = frame_value(FRAMES[5](shifted), q-1)
        if verify_frames:
            for frame in FRAMES[:5]:
                if frame_value(frame(shifted), q-1) != value:
                    raise ArithmeticError(f"Frame-dependent lower term at q={q-1}: {shifted}.")
        for j, entry in enumerate(value):
            total[j] += entry*coefficient
    return tuple(total), deletions


def scalar_from_completed(beta, q, value):
    scale = Fraction(prod(factorial(b-1) for b in beta), factorial(q-1))
    return tuple(c*scale for c in value)
