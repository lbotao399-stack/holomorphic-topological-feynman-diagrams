"""Independent polynomial replay in four named derivative directions.

No compact dummy-index reduction, Pluecker relation, Cartan restriction,
trace identities at special rank, or imports from the construction.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product
import json
from math import lcm
from pathlib import Path


def sign(seq):
    return (-1) ** sum(i > j for n, i in enumerate(seq) for j in seq[n + 1 :])


PERMS = [(p, sign(p)) for p in permutations("1234")]


@cache
def canonical(word):
    """Cyclicity only. Each printed letter is an odd first derivative."""
    if not word:
        return "", 1
    best = min(word[i:] + word[:i] for i in range(len(word)))
    shift = (word + word).index(best)
    if len(word) % 2 == 0 and any(
        (word + word)[i : i + len(word)] == best for i in range(1, len(word), 2)
    ):
        if any(
            (word + word)[i : i + len(word)] == best for i in range(0, len(word), 2)
        ):
            return best, 0
    return best, (-1) ** (shift * (len(word) - 1))


def trace_product(words):
    order = []
    coeff = 1
    odd = set()
    for w in words:
        key, scale = canonical(w)
        if not scale:
            return (), 0
        if len(key) % 2:
            if key in odd:
                return (), 0
            scale *= (-1) ** sum(u > key for u in odd)
            odd.add(key)
        order.append(key)
        coeff *= scale
    return tuple(sorted(order)), coeff


@cache
def expand(pattern):
    """Enumerate all 24 x 24 assignments, retaining integer coefficients."""
    tally = Counter()
    for (first, e), (second, f) in product(PERMS, repeat=2):
        slots = iter(first), iter(second)
        words = tuple("".join(next(slots[int(t)]) for t in word) for word in pattern)
        key, sgn = trace_product(words)
        if sgn:
            tally[key] += sgn * e * f
    return {w: v for w, v in tally.items() if v}


def add(table, pattern, weight):
    for k, v in expand(pattern).items():
        table[k] += weight * v


def network(lengths):
    """Resolve each adjoint as left minus right multiplication.

    The two junctions each have the two trace orientations. The opposite
    end of E_ij is E_ji. Thus a strand follows the first junction's
    successor, then the second's. Closed empty strands count as N.
    """
    paths = []
    first = 0
    for n in lengths:
        paths.append(list(range(first, first + n)))
        first += n
    cyclic = [((1, 2, 0), 1), ((2, 0, 1), -1)]
    for sides in product((0, 1), repeat=8):
        left = [[x for x in path if sides[x] == 0] for path in paths]
        right = [[x for x in reversed(path) if sides[x] == 1] for path in paths]
        for (top, a), (bottom, b) in product(cyclic, repeat=2):
            words = []
            seen = set()
            for start in range(3):
                if start in seen:
                    continue
                i = start
                word = []
                while i not in seen:
                    seen.add(i)
                    word.extend(right[i] + left[top[i]])
                    i = bottom[top[i]]
                words.append(word)
            yield words, a * b * (-1) ** sum(sides)


def graphs():
    """Integrated values of the original four orbits, including automorphisms."""
    result = defaultdict(Fraction)
    for lengths, kernel in [
        ((0, 4, 4), -20736),
        ((1, 3, 4), 18144),
        ((2, 2, 4), -40320),
        ((2, 3, 3), 90720),
    ]:
        determinants = [("00001111", 1)]
        if lengths == (2, 3, 3):
            determinants += [("00010111", -1), ("00100111", 1)]
        terms = Counter()
        for words, coeff in network(lengths):
            perm = sum(words, [])
            for mask, factor in determinants:
                # Move the odd fields into the trace order. Restore both
                # epsilon orders by actual numerical assignment below.
                orient = sign(perm) * sign([x for x in perm if mask[x] == "0"])
                orient *= sign([x for x in perm if mask[x] == "1"])
                pattern = tuple("".join(mask[x] for x in word) for word in words)
                terms[pattern] += coeff * factor * orient
        for pattern, c in terms.items():
            if c:
                add(result, pattern, Fraction(c, kernel))
    return dict(result)


def gradient_square(single):
    # Differentiate each trace in tr(1) tr(X^5) -5 tr(X) tr(X^4)
    # +10 tr(X^2) tr(X^3). The single-trace check uses tr(X^5) alone.
    terms = [(5, None)]
    if not single:
        terms = []
        for p, c in enumerate([1, -5, 10]):
            for k in (p, 5 - p):
                if k:
                    terms.append((k * c, 5 - k))
    result = defaultdict(Fraction)
    for (w, i), (v, j) in product(terms, repeat=2):
        u = () if i is None else ("0" * i,)
        t = () if j is None else ("1" * j,)
        m = i or 0
        n = j or 0
        # Contract the *two* open matrix words by the full trace Casimir.
        pattern = u + ("0" * (4 - m) + "1" * (4 - n),) + t
        add(result, pattern, Fraction(w * v, 25))
    return dict(result)


def differentiate(primitive, flip=False):
    """Expand both epsilons before differentiating the concrete letter Y_ij."""
    result = defaultdict(int)
    denom = lcm(*(Fraction(v).denominator for v in primitive.values()))
    for pattern, value in sorted(primitive.items()):
        value = int(Fraction(value) * denom)
        if flip:
            value = -value
            flip = False
        assert pattern.count("2") == 1
        for (p, sgn), (q, sgn2) in product(PERMS, repeat=2):
            first, second = iter(p), iter(q)
            text = ""
            for letter in pattern:
                if letter == "0":
                    text += next(first)
                elif letter == "1":
                    text += next(second)
                elif letter == "2":
                    i, j = next(first), next(second)
                    offset = len(text.replace("|", ""))
                    text += "*"
                else:
                    text += "|"
            for pair in (i + j, j + i):
                key, parity = trace_product(text.replace("*", pair).split("|"))
                if parity:
                    result[key] += parity * sgn * sgn2 * value * (-1) ** (offset + 1)
    return {k: Fraction(v, denom) for k, v in result.items() if v}


def combined(*terms):
    allkeys = set().union(*(d.keys() for f, d in terms))
    return {k: v for k in allkeys if (v := sum(f * d.get(k, 0) for f, d in terms))}


def main():
    data = json.loads(Path(__file__).with_name("primitive.json").read_text())
    bare = combined((1, graphs()))
    square = combined((1, gradient_square(False)))
    single = combined((1, gradient_square(True)))
    target = combined((1, bare), (Fraction(1, 1152), square))
    for key, value in [("single", single), ("mixed", target)]:
        actual = differentiate(data[key]["primitive"])
        control = differentiate(data[key]["primitive"], flip=True)
        assert actual == value and value and control != value
        print(
            key,
            "concrete nonzero words",
            len(value),
            "residual",
            len(combined((1, actual), (-1, value))),
            "flipped primitive residual",
            len(combined((1, control), (-1, value))),
        )
    assert combined((1, bare), (-Fraction(1, 1152), square)) != target
    print("bare words", len(bare), "tree words", len(square), "empty traces retained")
    print("mixed trace lengths", sorted({tuple(sorted(map(len, k))) for k in target}))


if __name__ == "__main__":
    main()
