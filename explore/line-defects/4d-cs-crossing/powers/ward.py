"""Rank-polynomial contractions of the six original two-loop Ward words."""
from collections import Counter
from itertools import combinations, permutations, product
import json

from sympy import Rational, Symbol, expand, factor, pi


def rank_degree(trace, order, where, target, source):
    # Labels 0,...,3 designate distinct fixed basis values.
    # Labels 4,...,9 are the six summed indices of c,d,e.
    rows = {"a": (0, 1), "b": (1, 0), "c": (4, 5), "d": (6, 7), "e": (8, 9)}
    labels = list(range(10))

    def identify(a, b):
        low, high = sorted([labels[a], labels[b]])
        if low != high:
            labels[:] = [low if x == high else x for x in labels]

    for x, y in zip(trace, trace[1:] + trace[:1]):
        identify(rows[x][1], rows[y][0])
    for j in range(len(target)):
        last = target[j]
        for name, slot in zip(order, where):
            if slot == j:
                identify(last, rows[name][1])  # trace-dual matrix unit
                last = rows[name][0]
        identify(last, source[j])
    if labels[:4] != [0, 1, 2, 3]:
        return None
    return len(set(labels)) - 4


def contraction(d, sign):
    # Restrict to d distinct occupied tensor slots. On each d-subset the
    # alternating result is a multiple of the d-slot action of [E12,E21].
    target = (0,) * d if sign == 1 else (0, 2, 3)[:d]
    inputs = {target: 1}
    if sign == -1:
        inputs = {perm: (-1) ** sum(i > j for i, j in combinations(perm, 2))
                  for perm in permutations(target)}
    result = {}
    for order in permutations("cde"):
        answer = Counter()
        for where in product(range(d), repeat=3):
            if len(set(where)) != d:
                continue
            for source, sgn in inputs.items():
                for left, cl in (("acd", 1), ("cad", -1), ("dac", -1), ("dca", 1)):
                    for right, cr in (("be", 1), ("eb", -1)):
                        power = rank_degree(left + right, order, where, target, source)
                        if power is not None:
                            answer[power] += cl*cr*sgn
        result["".join(order)] = {k:v for k,v in sorted(answer.items()) if v}
    return result

def check():
    n, m = Symbol("N"), Symbol("m")
    result = {}
    for sign, name in [(1, "symmetric"), (-1, "exterior")]:
        words = {}
        weighted = 0
        for d, multiplicity in enumerate([1, m-1, (m-1)*(m-2)/2], 1):
            values = {
                order: sum(v*n**k for k, v in coefficients.items())
                for order, coefficients in contraction(d, sign).items()
            }
            unit = d if sign == 1 else 1  # coefficient of rho([a,b])
            normalized = [1+n**2/6, 3+sign*n, 2][d-1]
            assert expand(sum(values.values())-6*unit*normalized) == 0
            for order, value in values.items():
                middle = order[1] == "d"
                weight = Rational(1, 72)+(Rational(1, 24) if middle else Rational(-1, 48))/pi**2
                weighted += value*weight*multiplicity/unit
            words[d] = dict(word_test={k:str(v) for k,v in values.items()},
                            average_over_unit=str(normalized))
        gamma = n**2/144 + n**2/(48*pi**2) + (m**2+sign*(m-1)*n)/24
        assert expand(weighted-2*gamma) == 0
        assert expand(gamma.subs(m, 1)-n**2/144-n**2/(48*pi**2)-Rational(1, 24)) == 0
        if sign == -1:
            assert expand(gamma.subs(m, n-1)-gamma.subs(m, 1)) == 0
        result[name] = dict(occupied_subsets=words, e2=str(factor(gamma)))
    return result


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
