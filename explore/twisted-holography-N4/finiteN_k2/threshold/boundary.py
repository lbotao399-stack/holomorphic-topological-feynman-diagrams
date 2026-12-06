"""Exact derivative-free SU(2) and U(2) relative cohomology in the threshold sector."""

import json
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
from holography import bg_words, rank_mod, uN_q0  # noqa: E402


# All derivative-free letters occur by level six. Keep the repository's letter IDs and signs.
ALG, KEYS = bg_words.n4_letters(6)
LETTERS = tuple(i for i, (m, n, _) in enumerate(KEYS) if m == n == 0)
INDEX = {KEYS[i][2]: i for i in LETTERS}
GAMMA = tuple(INDEX[(i,)] for i in (1, 2, 3))
BETA = (INDEX[(2, 3)], INDEX[(1, 3)], INDEX[(1, 2)])
BETA_SIGN = (1, -1, 1)  # theta^3 theta^1 = -theta^1 theta^3
TARGET = (4, 4, 4)
EVAL = uN_q0.Evaluator(ALG, 2, special=True)
ONE = {0: 1}

# Each odd component has one exterior bit. A four-bit digit suffices for every even exponent
# since the sum of the three theta charges is at most twelve.
ODD_COMPONENTS = {}
EVEN_COMPONENTS = {}
for letter in LETTERS:
    table = ODD_COMPONENTS if ALG.par[letter] else EVEN_COMPONENTS
    for i, j in ((0, 0), (0, 1), (1, 0)):
        table[letter, i, j] = len(table)
ODD_MASK = (1 << len(ODD_COMPONENTS)) - 1


def pack(components):
    key = 0
    for variable in components:
        if variable in ODD_COMPONENTS:
            key += 1 << ODD_COMPONENTS[variable]
        else:
            key += 1 << (len(ODD_COMPONENTS) + 4 * EVEN_COMPONENTS[variable])
    return key


@cache
def crossing(left, right):
    if left & right:
        return 0
    parity = 0
    while left:
        bit = left & -left
        parity ^= ((bit - 1) & right).bit_count() & 1
        left ^= bit
    return -1 if parity else 1


def add(target, poly, factor=1):
    for key, coefficient in poly.items():
        new = target.get(key, 0) + factor * coefficient
        if new:
            target[key] = new
        else:
            target.pop(key, None)


def multiply(left, right):
    out = defaultdict(int)
    for i, a in left.items():
        for j, b in right.items():
            sign = crossing(i & ODD_MASK, j & ODD_MASK)
            if sign:
                out[i + j] += sign * a * b
    return {key: value for key, value in out.items() if value}


@cache
def trace(word):
    return {pack(variables): c for variables, c in EVAL.trace(word).items()}


@cache
def dtrace(word):
    out = {}
    for other, c in ALG.Qword(word).items():
        add(out, trace(other), c)
    return out


def trace_product(words, differentiate=False):
    value, deriv, parity = ONE, {}, 0
    for w in words:
        if differentiate:
            deriv = multiply(deriv, trace(w))
            add(deriv, multiply(value, dtrace(w)), (-1) ** parity)
        value = multiply(value, trace(w))
        parity ^= ALG.pword(w)
    return deriv if differentiate else value


def threshold_words():
    """Choi et al., (2.3), as an ordered trace product up to a common nonzero factor."""
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        for a, sign in ((i, 1), (j, -1)):
            coeff = sign * BETA_SIGN[a] * BETA_SIGN[k] * BETA_SIGN[j]
            yield (
                coeff,
                ((BETA[a], GAMMA[a]), (BETA[k], GAMMA[i]), (BETA[j], BETA[i], BETA[i])),
            )


def threshold_value(differentiate=False):
    value = {}
    for c, words in threshold_words():
        add(value, trace_product(words, differentiate), c)
    return value


@cache
def invariant_generators(n):
    return tuple(w for w in combinations_with_replacement(LETTERS, n) if trace(w))


def cochain_ranks():
    """Use any number of metric pairings and at most one alternating volume tensor."""
    chains = defaultdict(rank_mod.SpanQ)
    images = defaultdict(rank_mod.SpanQ)
    pairs = invariant_generators(2)

    def visit(words, weight, degree, value, start):
        if weight[0] >= weight[1] >= weight[2]:
            key = (weight, degree)
            if chains[key].add(value):
                images[key].add(trace_product(words, differentiate=True))
        for index in range(start, len(pairs)):
            pair = pairs[index]
            above = tuple(a + b for a, b in zip(weight, ALG.wword(pair)))
            if max(above) > 4:
                continue
            larger = multiply(value, trace(pair))
            if larger:
                visit(
                    words + (pair,), above, degree + 2, larger, index + ALG.pword(pair)
                )

    visit((), (0, 0, 0), 0, ONE, 0)
    for triple in invariant_generators(3):
        visit((triple,), ALG.wword(triple)[:3], 3, trace(triple), 0)
    ranks = {key: (chains[key].dim(), images[key].dim()) for key in chains}
    return ranks, images


def central_monomials():
    result = Counter({((0, 0, 0), 0): 1})
    for letter in LETTERS:
        shift = ALG.w[letter][:3]
        next_result = Counter(result)
        for (weight, degree), count in result.items():
            for n in range(1, 2 if ALG.par[letter] else 5):
                above = tuple(a + n * b for a, b in zip(weight, shift))
                if max(above) <= 4:
                    next_result[above, degree + n] += count
        result = next_result
    return result


def weight_counts(central):
    """Independent Cartan-weight character of the graded-symmetric cochains."""
    counts = Counter({((0, 0, 0), 0, 0): 1})
    for letter in LETTERS:
        for color in (-1, 0, 0, 1) if central else (-1, 0, 1):
            shifted = Counter(counts)
            for (weight, degree, cartan), count in counts.items():
                for n in range(1, 2 if ALG.par[letter] else 5):
                    above = tuple(a + n * b for a, b in zip(weight, ALG.w[letter][:3]))
                    if max(above) <= 4:
                        shifted[above, degree + n, cartan + n * color] += count
            counts = shifted
    return {(w, y): counts[w, y, 0] - counts[w, y, 1] for w, y, z in counts if z == 0}


def quadratic_cycles():
    """Kernel of the universal single-trace differential in length two."""
    cycles, pivots = [], {}
    for word in invariant_generators(2):
        form = {}
        for image, coeff in ALG.Qword(word).items():
            sign, cyclic = ALG.canon_cyclic(image)
            if sign:
                add(form, {cyclic: sign * coeff})
        lift = {word: 1}
        while form:
            pivot = min(form)
            if pivot not in pivots:
                pivots[pivot] = form, lift
                break
            row, previous = pivots[pivot]
            a, b = form[pivot], row[pivot]
            form = {k: b * v for k, v in form.items()}
            lift = {k: b * v for k, v in lift.items()}
            add(form, row, -a)
            add(lift, previous, -a)
        if not form:
            value = {}
            for w, c in lift.items():
                assert ALG.wword(w) == ALG.wword(word)
                add(value, trace(w), c)
            cycles.append((ALG.wword(word)[:3], ALG.pword(word), value))
    return cycles


def stable_ranks(images):
    cycles = quadratic_cycles()
    assert len(cycles) == 17
    augmented = defaultdict(rank_mod.SpanQ)
    for (w, y), space in images.items():
        augmented[w, y + 1].piv = dict(space.piv)

    def visit(start, weight, degree, value):
        if weight[0] >= weight[1] >= weight[2]:
            augmented[weight, degree].add(value)
        for i in range(start, len(cycles)):
            step, parity, factor = cycles[i]
            above = tuple(a + b for a, b in zip(weight, step))
            if max(above) <= 4:
                larger = multiply(value, factor)
                if larger:
                    visit(i + parity, above, degree + 2, larger)

    visit(0, (0, 0, 0), 0, ONE)
    return {key: span.dim() for key, span in augmented.items()}


def calculate():
    ranks, images = cochain_ranks()
    augmented = stable_ranks(images)
    excess = {
        key: size - outgoing - augmented.get(key, 0)
        for key, (size, outgoing) in ranks.items()
        if size - outgoing != augmented.get(key, 0)
    }
    assert excess == {(TARGET, 7): 1}
    incoming = images[TARGET, 6]
    for (w, degree), count in weight_counts(False).items():
        if w[0] >= w[1] >= w[2]:
            assert ranks.get((w, degree), (0, 0))[0] == count

    state = threshold_value()
    assert state and not threshold_value(differentiate=True)
    before = incoming.dim()
    assert incoming.add(state) and incoming.dim() == before + 1
    for letter in LETTERS:
        square = {}
        for w, c in ALG.Qword((letter,)).items():
            add(square, ALG.Qword(w), c)
        assert not square

    def at(w, y):
        return ranks.get((tuple(sorted(w, reverse=True)), y), (0, 0))

    u2 = Counter()
    for (w, n), coeff in central_monomials().items():
        rem = tuple(a - b for a, b in zip(TARGET, w))
        for degree in range(13 - n):
            for column, count in enumerate(at(rem, degree)):
                u2[degree + n, column] += coeff * count
    direct_u2 = weight_counts(True)
    records = {}
    for group in ("SU(2)", "U(2)"):
        rows = []
        incoming_rank = 0
        for degree in range(13):
            if group == "SU(2)":
                count, outgoing = at(TARGET, degree)
            else:
                count, outgoing = u2[degree, 0], u2[degree, 1]
                assert count == direct_u2.get((TARGET, degree), 0)
            if count:
                rows.append(
                    [
                        degree,
                        count,
                        incoming_rank,
                        outgoing,
                        count - incoming_rank - outgoing,
                    ]
                )
            incoming_rank = outgoing
        records[group] = rows
    assert next(row[-1] for row in records["SU(2)"] if row[0] == 7) == 1
    return {
        "columns": ["Y", "invariants", "incoming_rank", "outgoing_rank", "cohomology"],
        "sector": [4, 4, 4, 0, 0],
        "rational_ranks": records,
        "threshold_component_monomials": len(state),
        "threshold_boundary_rank": before,
        "rank_with_threshold": incoming.dim(),
        "quadratic_graviton_cycles": 17,
        "sorted_subsectors": len({w for w, y in ranks}),
        "threshold_U2_graviton_ranks": [
            row[-1] - int(row[0] == 7) for row in records["U(2)"]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2))
