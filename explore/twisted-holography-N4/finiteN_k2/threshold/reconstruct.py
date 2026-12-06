"""Recover the primitive from the small charge sector using exact column elimination."""

from collections import Counter, defaultdict
from fractions import Fraction

from boundary import ALG, BETA, BETA_SIGN, add
from brane import M, MM, P, R, T, VACUUM, load_primitive, multiply, prefactors, trace
from holography.bg_complex import BG1

BG = BG1(ALG)


def candidates(letters, antifields, kinds, ber):
    """All rank-charge monomials at fixed letter content and antifield degree."""
    counts = Counter(letters)
    alphabet = tuple(sorted(counts))
    available = tuple(counts[i] for i in alphabet)
    gens = []

    def append_letters(word, used):
        if word:
            for kind in kinds:
                if kind == T and ALG.canon_cyclic(word) != (1, word):
                    continue
                degree = int(kind in (P, MM)) + 2 * int(kind == R)
                charge = int(kind == M) - int(kind == R)
                if degree <= antifields:
                    gens.append(((kind, word), used, degree, charge))
        for i, letter in enumerate(alphabet):
            if used[i] < available[i]:
                new = list(used)
                new[i] += 1
                append_letters(word + (letter,), tuple(new))

    append_letters((), (0,) * len(alphabet))
    gens.sort()
    result = []

    def append_factors(start, remaining, degree, charge, factors):
        if not any(remaining):
            if degree == 0 and charge >= 0:
                sign, mono = BG.canon(factors + ((M, ()),) * charge)
                if sign:
                    result.append(mono)
            return
        if degree > sum(remaining) * (2 if R in kinds else 1):
            return
        for i in range(start, len(gens)):
            g, used, cost, gain = gens[i]
            if cost > degree or (charge < gain and degree - cost < 2):
                continue
            if any(a > b for a, b in zip(used, remaining)):
                continue
            new = tuple(b - a for a, b in zip(used, remaining))
            append_factors(
                i + BG.par(g), new, degree - cost, charge - gain, factors + (g,)
            )

    append_factors(0, available, antifields, ber, ())
    return result


def solve_block(letters, degree, target):
    kinds = (T, M, P) if degree == 1 else (T, M, P, MM, R)
    domain = candidates(letters, degree, kinds, 2)
    domain.sort(key=lambda m: (-m.count((M, ())), sum(t == T for t, w in m), m))
    columns = [("Delta", m) for m in domain]
    if degree == 3:
        relative = candidates(letters, degree - 2, (T, M, P, MM, R), 3)
        columns = [("rho", m) for m in relative] + columns
    pivots, operations = {}, []
    remainder, used = dict(target), {}
    for kind, mono in columns:
        column = BG.Dr(mono) if kind == "rho" else BG.Delta(list(mono), 2)
        subtracted = {}
        while column and min(column) in pivots:
            pivot = min(column)
            index, previous = pivots[pivot]
            coeff = column[pivot]
            add(column, previous, -coeff)
            subtracted[index] = coeff
        if not column:
            continue
        pivot = min(column)
        scale = Fraction(1, column[pivot])
        pivots[pivot] = (
            len(operations),
            {key: value * scale for key, value in column.items()},
        )
        operations.append((kind, mono, scale, subtracted))
        while remainder and min(remainder) in pivots:
            pivot = min(remainder)
            index, row = pivots[pivot]
            coeff = remainder[pivot]
            add(remainder, row, -coeff)
            used[index] = coeff
        if not remainder:
            break
    if remainder:
        raise ArithmeticError(
            f"Target lies outside the column space for {letters}, degree {degree}"
        )
    primitive, relation = {}, {}
    for i in reversed(range(len(operations))):
        if i in used:
            kind, mono, scale, previous = operations[i]
            coefficient = used[i] * scale
            add(relation if kind == "rho" else primitive, {mono: coefficient})
            add(used, previous, -coefficient)
    return primitive, relation


def unflavoured(poly):
    return {tuple((t, w) for t, w, a, b in mono): c for mono, c in poly.items()}


def differential(poly):
    result = {}
    for m, c in poly.items():
        add(result, BG.Q(list(m)), c)
    return result


def reconstruct():
    expected = {name: unflavoured(p) for name, p in load_primitive().items()}
    _, target = prefactors(0)
    residual = unflavoured(multiply(VACUUM, target))
    atom = unflavoured(
        multiply(VACUUM, trace((BETA[1], BETA[0], BETA[0]), BETA_SIGN[1]))
    )
    assert atom == expected["C0"]
    add(residual, differential(atom), -1)
    for degree in range(1, 4):
        blocks = defaultdict(dict)
        for mono, c in residual.items():
            content = tuple(sorted(i for _, w in mono for i in w))
            blocks[content][mono] = c
        primitive, relation = {}, {}
        for letters, target in sorted(blocks.items()):
            terms, witness = solve_block(letters, degree, target)
            add(primitive, terms)
            add(relation, witness)
        assert primitive == expected[f"C{degree}"]
        assert relation == expected.get(f"rho{degree - 1}", {})
        residual = {m: -c for m, c in differential(primitive).items()}
        print(
            f"Antifield degree {degree}: {len(primitive)} terms, {len(relation)} relation terms."
        )
    assert not residual


if __name__ == "__main__":
    reconstruct()
