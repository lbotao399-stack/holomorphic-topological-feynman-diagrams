"""All distinguished-leaf comparisons and all double contractions through order three."""

from argparse import ArgumentParser
from itertools import combinations, permutations, product

from cycle import histories, trees
from rank import replay
from ward import necklaces


def markings(pattern):
    comparisons, histories_count = 0, 0
    for a in range(4):
        for inner, outer in product(trees(3-a), trees(a)):
            count, base = histories(inner, outer, pattern, 0)
            histories_count += count
            for marked in (*range(1, 9), *range(-4, 0)):
                direct_count, modified = histories.__wrapped__(inner, outer, pattern, marked)
                multiplier = (-1) ** marked if marked >= 0 else 1
                assert direct_count == count and modified.keys() == base.keys()
                assert all(modified[k] == multiplier * c for k, c in base.items())
                comparisons += len(base)
    histories.cache_clear()
    return dict(assignments=histories_count, signed_coefficients_compared=comparisons)


def double_cuts(n):
    count = 0
    for a in range(1, n+1):
        for inner, outer in product(trees(n-a), trees(a)):
            for vs in combinations(inner.outputs, 2):
                for js in permutations(range(len(outer.spokes)), 2):
                    for first in permutations(range(n), len(inner.spokes)):
                        rest = n - len(first)
                        for remaining in permutations(range(rest)):
                            unused = iter(remaining)
                            second = tuple(vs[js.index(j)] if j in js else len(inner.outputs) + next(unused)
                                           for j in range(len(outer.spokes)))
                            pair = []
                            for k in (0, 1):
                                middle = tuple(int(t != vs[k]) for t in inner.outputs) + (0,)*rest
                                s = inner.component_sign(("s", vs[k]), (0,)*n, first)
                                pair.append(s * outer.component_sign(("d", js[1-k]), middle, second))
                            assert pair[0] == -pair[1]
                            count += 1
    return count


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = {}
    for word in necklaces():
        rows[word] = markings(word)
        print(word, rows[word]["signed_coefficients_compared"], flush=True)
    replay("markings.json", dict(cycles=rows, double_cuts=[double_cuts(n) for n in (1,2,3)]), args.write)
