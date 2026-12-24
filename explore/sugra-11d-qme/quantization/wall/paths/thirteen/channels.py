"""Metric projection of the three skew tests at the old sixth mark."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial


def contracted(words, master, labels, signs, dimension):
    # Matrix x in a cycle has legs x0 and x1, leaving in the forward order.
    # Prefix a duplicate label at the second occurrence on the old trace.
    links = defaultdict(list)

    edge = 0

    def connect(a, b, x=0):
        nonlocal edge
        edge += 1
        links[a].append((b, x, edge))
        links[b].append((a, -x, edge))

    for old, cycles in ((False, words), (True, [master])):
        for word in cycles:
            for i, a in enumerate(word):
                b = word[(i + 1) % len(word)]
                connect((a, old, 1), (b, old, 0))
                if a not in labels:
                    connect((a, old, 0), (a, old, 1), 1)

    weight = Fraction((-1) ** sum(signs), 2 ** len(labels))
    for a, direct in zip(labels, signs, strict=True):
        for j in (0, 1):
            connect((a, False, j), (a, True, j if direct else 1 - j))

    pairs = []
    while links:
        slot = next(iter(links))
        seen = []
        previous = None
        while slot in links:
            options = links.pop(slot)
            assert len(options) == 2
            nxt, sign, previous = next(item for item in options if item[2] != previous)
            if sign:
                seen.append(slot[0])
                weight *= sign
            slot = nxt
        if not seen:
            weight *= dimension
        elif len(seen) == 2:
            pairs.append("".join(sorted(seen)))
        else:
            return (), 0
    return tuple(sorted(pairs)), weight


def projector(words, labels, free, dimension=16):
    ans = Counter()
    for tail in permutations(labels[1:] + free):
        for choices in product((0, 1), repeat=len(labels)):
            pairs, val = contracted(
                words, (labels[0], *tail), labels, choices, dimension
            )
            ans[pairs] += val / factorial(len(tail))
    return {k: v for k, v in ans.items() if v}


def direct_trace(seq):
    # Evaluate a word of oriented coordinate-plane rotations directly.
    val = 0
    for start in seq[0]:
        result, col = 1, start
        for i, j in seq:
            if col == i:
                col = j
            elif col == j:
                col, result = i, -result
            else:
                result = 0
                break
        if col == start:
            val += result
    return val


def check_axis(words, labels, free, pair, answer, n):
    # A separate two-plane per retained pair extracts just that coefficient.
    # Eight colours suffice in these small cores.
    pairs = {s: (2 * i, 2 * i + 1) for i, p in enumerate(pair) for s in p}
    target = tuple(sorted(pair))
    val = 0
    for chosen in product(combinations(range(n), 2), repeat=len(labels)):
        values = pairs | dict(zip(labels, chosen, strict=True))
        factor = 1
        for word in words:
            factor *= direct_trace([values[s] for s in word])
        if not factor:
            continue
        val += factor * sum(
            direct_trace([values[labels[0]], *(values[a] for a in order)])
            for order in permutations(labels[1:] + free)
        )
    expected = Fraction(
        val, factorial(len(labels + free) - 1) * (-2) ** (len(labels) + len(pair))
    )
    assert expected == answer.get(target, 0), (words, target, expected, answer)


def symbol_test():
    # A kernel symbol at ten labels has m>=7. Acting on an exterior
    # five-column by any linear momentum substitution leaves order <= 1.
    possible = [
        (m, l)
        for m in range(11)
        for l in range(2)
        if m >= 7 and (m - l) % 2 and m - l < 7
    ]
    assert not possible
    print("common-bracket discrepancy at ten labels", possible)


def test():
    patterns = [
        (["AB"], "AB", "fg", ("fg",)),
        (["ABxy"], "AB", "fg", ("fg", "xy")),
        (["AxBy"], "AB", "fg", ("fx", "gy")),
        (["AB"], "AB", "fghi", ("fg", "hi")),
        (["AB", "Cx"], "ABC", "fgh", ("fg", "hx")),
        (["ABCx"], "ABC", "fgh", ("fg", "hx")),
        (["ABxCyz"], "ABC", "fgh", ("fg", "hx", "yz")),
        (["AxByCz"], "ABC", "fgh", ("fx", "gy", "hz")),
    ]
    for words, labels, free, pair in patterns:
        r = projector(words, labels, free)
        print("metric", "*".join(words), "x SymTr", labels + free, "terms", len(r))
        print(" ", " ".join("*".join(k) + "=" + str(v) for k, v in sorted(r.items())))
        for n in (6, 8):
            check_axis(words, labels, free, pair, projector(words, labels, free, n), n)
    print("independent plane tests", 2 * len(patterns))


if __name__ == "__main__":
    symbol_test()
    test()
