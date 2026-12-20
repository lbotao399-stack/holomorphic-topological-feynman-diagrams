"""Two opposite screening charges on neutral Heisenberg states.

Positive integers are oscillator energies, negative labels never occur on
input. The numerical sign labels distinguish the two charged target modules.
"""

from functools import cache
from itertools import combinations, permutations
from math import factorial

PRIME = 1009


@cache
def states(sheets, weight):
    """Ordered monomials in the negative modes J_(sheet,-energy)/c."""
    if not weight:
        return ((),)
    result = []
    for energy in range(1, weight + 1):
        for rest in states(sheets, weight - energy):
            if rest and energy > rest[0][0]:
                continue
            for sheet in range(sheets):
                if rest and (energy, sheet) > rest[0]:
                    continue
                result.append(((energy, sheet),) + rest)
    return tuple(result)


@cache
def creation(weight, i, sign):
    """Taylor term of exp[sign sum (a_i(-m)-a_(i+1)(-m)) t^m/m]."""
    result = []
    for word in states(2, weight):
        out = tuple((m, i + j) for m, j in word)
        value = 1
        for m, j in set(word):
            n = word.count((m, j))
            value *= (m * sign * (-1) ** j) ** n * factorial(n)
        result.append((out, pow(value, -1, PRIME)))
    return tuple(result)


def action(word, i, sign):
    # Expand each contraction by moving the current mode across the
    # charged field. A contracted mode of energy m contributes t^(-m).
    partial = {(0, ()): 1}
    for m, j in word:
        nxt = {}
        for (drop, rest), value in partial.items():
            key = drop, rest + ((m, j),)
            nxt[key] = nxt.get(key, 0) + value
            if j == i or j == i + 1:
                key = drop + m, rest
                nxt[key] = nxt.get(key, 0) + (-sign if j == i else sign) * value
        partial = nxt
    result = {}
    for (drop, rest), value in partial.items():
        if not drop:
            continue
        for tail, v in creation(drop - 1, i, sign):
            key = tuple(sorted(rest + tail))
            result[key] = (result.get(key, 0) + value * v) % PRIME
    return {key: value for key, value in result.items() if value}


def rank(sheets, weight):
    rows = {}
    for col, word in enumerate(sorted(states(sheets, weight), key=len)):
        for i in range(sheets - 1):
            # Reversing the charge changes sign on every removed or created
            # mode. Thus addition and subtraction isolate the two column
            # parities at a fixed output. Check that relation on every entry.
            plus = action(word, i, 1)
            minus = action(word, i, -1)
            assert plus.keys() == minus.keys()
            for target, value in plus.items():
                assert (
                    minus[target] == (-1) ** (len(word) + len(target)) * value % PRIME
                )
                rows.setdefault((i, len(word) % 2, target), {})[col] = value
    reduced = {}
    for row in sorted(rows.values(), key=len):
        while row:
            first = min(row)
            if first not in reduced:
                inv = pow(row[first], -1, PRIME)
                reduced[first] = {j: v * inv % PRIME for j, v in row.items()}
                break
            scale = row[first]
            for j, v in reduced[first].items():
                new = (row.get(j, 0) - scale * v) % PRIME
                if new:
                    row[j] = new
                else:
                    row.pop(j, None)
    return len(reduced)


def character(sheets, degree):
    coeff = [1] + [0] * degree
    for m in range(1, degree + 1):
        for _ in range(min(m, sheets)):
            for n in range(m, degree + 1):
                coeff[n] += coeff[n - m]
    return coeff


def weyl(sheets):
    end = sheets * (sheets * sheets - 1) // 6
    expected = [1] + [0] * end
    pairs = list(combinations(range(sheets), 2))
    for i, j in pairs:
        for k in range(end, j - i - 1, -1):
            expected[k] -= expected[k - (j - i)]
    seen = [0] * (end + 1)
    for perm in permutations(range(sheets)):
        exponent = sum((i - j) ** 2 for i, j in enumerate(perm))
        assert exponent % 2 == 0
        seen[exponent // 2] += (-1) ** sum(perm[i] > perm[j] for i, j in pairs)
    assert seen == expected


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for sheets in range(1, 9):
        weyl(sheets)
    print("Weyl numerators for 1..8 sheets pass")
    print("screening matrices modulo", PRIME)
    for sheets, degree in [(2, 10), (3, 8), (4, 6)]:
        expected = character(sheets, degree)
        print("sheets", sheets, "weight, states, rank, nullity")
        for n in range(degree + 1):
            dim = len(states(sheets, n))
            value = rank(sheets, n)
            assert dim - value == expected[n], (sheets, n, dim, value, expected[n])
            print(n, dim, value, dim - value)


if __name__ == "__main__":
    main()
